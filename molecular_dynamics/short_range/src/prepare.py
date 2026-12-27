"""Write one common snapshot and build instrumented templates from pinned OpenMM headers."""
from pathlib import Path
import hashlib, os, re, sys
import numpy as np
import openmm as mm
from openmm import app, unit
root=Path(__file__).resolve().parents[2]
data=root/'data/v1'
g=app.GromacsGroFile(str(data/'warm.gro'))
top=app.GromacsTopFile(str(data/'topol.top'), periodicBoxVectors=g.getPeriodicBoxVectors(),includeDir=os.environ['GMX_INC'])
s=top.createSystem(nonbondedMethod=app.PME,nonbondedCutoff=1*unit.nanometer,constraints=app.HBonds,rigidWater=True)
nb=next(f for f in s.getForces() if isinstance(f,mm.NonbondedForce))
n=nb.getNumParticles()
assert n==8867 and not nb.getUseSwitchingFunction()
box=np.asarray(g.getPeriodicBoxVectors().value_in_unit(unit.nanometer))
assert np.array_equal(box,np.diag(np.diag(box)))
with open('snap.dat','w') as file:
    print(n,nb.getNumExceptions(),*np.diag(box),file=file)
    for i,pos in enumerate(g.positions.value_in_unit(unit.nanometer)):
        q,sig,eps=nb.getParticleParameters(i)
        print(*pos,q.value_in_unit(unit.elementary_charge),sig.value_in_unit(unit.nanometer),eps.value_in_unit(unit.kilojoule_per_mole),file=file)
    for i in range(nb.getNumExceptions()):
        print(*nb.getExceptionParameters(i)[:2],file=file)
# Only modify a temporary copy. Pin the original header so a mismatched build fails.
source=Path(sys.argv[1])/'openmm/cpu/CpuNonbondedForceFvec.h'
assert hashlib.sha256(source.read_bytes()).hexdigest()=='e0a84f9e97e2bc7ea7fa501013da1950fefd0b6fafd15d0a45905630284ee60e'
h=source.read_text().replace('CpuNonbondedForceFvec','StageKernel')
h=re.sub(r'template\s*<typename FVEC>', 'template<typename FVEC, int S>',h)
h=h.replace('StageKernel<FVEC>', 'StageKernel<FVEC,S>')
def edit(old,new):
    global h
    assert h.count(old)==1,old
    h=h.replace(old,new)
def before(old,new):edit(old,new+'\n        '+old)
before('calculateBlockIxnHandler<BlockType::EWALD>', 'if constexpr (S==0) return;')
before('const int32_t* blockAtom = &neighborList->getSortedAtoms()[blockSize*blockIndex];\n    fvec4 blockAtomPosq',
       'if constexpr (S==8) stats[blockIndex].pbc=PERIODIC_TYPE;')
# Direct vector indexing is valid only for the non-dense cutoff list.
edit('while (neighbors.next()) {','''const std::vector<int>* ids=nullptr;
    const std::vector<int16_t>* masks=nullptr;
    if constexpr (S==9 || S==12 || S==19) {
        ids=&neighborList->getBlockNeighbors(blockIndex);
        masks=&neighborList->getBlockExclusions(blockIndex);
    }
    for (size_t off=0; (S==9 || S==12 || S==19) ? off<ids->size() : neighbors.next(); ++off) {''')
edit('int atom = neighbors.getNeighbor();','''int atom = (S==9 || S==12 || S==19) ? (*ids)[off] : neighbors.getNeighbor();
        if constexpr(S==1) { asm volatile(""::"r"(atom)); continue; }
        if constexpr(S==8) stats[blockIndex].groups++;''')
edit('~neighbors.getExclusions()', '~((S==9 || S==12 || S==19) ? (*masks)[off] : neighbors.getExclusions())')
before('if (PERIODIC_TYPE == PeriodicPerAtom)\n            atomPos -=', 'if constexpr(S==15) { hold(atomPos); continue; }')
before('getDeltaR<PERIODIC_TYPE>(atomPos,', 'if constexpr(S==16) { hold(atomPos); continue; }')
before('auto include = FVEC::expandBitsToMask', 'if constexpr(S==17) { hold(r2); continue; }')
before('if (!any(include))', 'if constexpr(S==18) { asm volatile(""::"w"(static_cast<int32x4_t>(include))); continue; }')
before('const auto inverseR = rsqrt(r2);','''if constexpr(S==2 || S==19) { hold(r2); continue; }
        if constexpr(S==8) {
            auto& c=stats[blockIndex]; c.active++;
            if(atomParameters[atom].second!=0) c.lj++;
            for(int t=0;t<4;t++) if(include[t]) {
                c.valid++; c.ljvalid+=(atomParameters[atom].second!=0 && atomParameters[blockAtom[t]].second!=0);
            }
        }''')
before('FVEC energy, dEdR;', 'if constexpr(S==3) { hold(inverseR); hold(r); continue; }')
edit('if (atomEpsilon != 0.0f)', 'if (S!=10 && atomEpsilon != 0.0f)')
before('const auto chargeProd = blockAtomCharge*posq[4*atom+3];', 'if constexpr(S==4) { hold(dEdR); hold(r); continue; }')
edit('dEdR += chargeProd*inverseR*approximateFunctionFromTable(ewaldScaleTable, r, FVEC(ewaldDXInv));',
     'if constexpr(S!=11) dEdR += chargeProd*inverseR*approximateFunctionFromTable(ewaldScaleTable, r, FVEC(ewaldDXInv));')
before('// Accumulate energies.', 'if constexpr(S==5) { hold(dEdR); continue; }')
before('float* const atomForce = forces+4*atom;', 'if constexpr(S==6) continue;')
edit('if (useSwitch) {','if (S!=12 && useSwitch) {')
edit('if (BLOCK_TYPE == BlockType::EWALD && ljpme)', 'if (S!=12 && BLOCK_TYPE == BlockType::EWALD && ljpme)')
Path('stage.h').write_text(h)
