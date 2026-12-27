"""Build cumulative stops and leave-one-out contrasts from the actual ordered header."""
import re,sys
from pathlib import Path
src=Path(__file__).resolve().parent
base=src.parents[2]/'src'
h=Path('ordered.h').read_text().replace('CpuNonbondedForceFvec','StageKernel')
h=re.sub(r'template\s*<typename FVEC>', 'template<typename FVEC, int S>',h)
h=h.replace('StageKernel<FVEC>', 'StageKernel<FVEC,S>')
def edit(a,b):
    global h
    assert h.count(a)==1,a
    h=h.replace(a,b)
def before(a,b):edit(a,b+'\n        '+a)
before('const auto inverseR = rsqrt(r2);','''if constexpr(S==17) {
            auto& c=stats[blockIndex];
            c.pbc=PERIODIC_TYPE;
            c.active++;
            c.lj+=atomParameters[atom].second!=0;
            for(int k=0;k<4;k++) if(include[k]){
                c.valid++;
                c.ljvalid+=atomParameters[atom].second!=0 && atomParameters[blockAtom[k]].second!=0;
            }
        }
        if constexpr(S<10){
            asm volatile(""::"w"(float32x4_t(dx)),"w"(float32x4_t(dy)),"w"(float32x4_t(dz)),"w"(float32x4_t(r2)),
                         "w"(int32x4_t(include)),"r"(atom));
        }
        if constexpr(S==0) continue;
        if constexpr(S==1 || S==2){
            auto y=vrsqrteq_f32(r2);
            if constexpr(S==2) y=vmulq_f32(y,vrsqrtsq_f32(vmulq_f32(y,r2),y));
            hold(fvec4(y));continue;
        }''')
before('FVEC energy, dEdR;', '''if constexpr(S==3){hold(inverseR);hold(r);continue;}''')
edit('if (atomEpsilon != 0.0f)', 'if (S!=13 && atomEpsilon != 0.0f)')
before('const auto chargeProd = blockAtomCharge*posq[4*atom+3];',
'''if constexpr(S==4){hold(dEdR);hold(inverseR);hold(r);continue;}''')
edit('dEdR += chargeProd*inverseR*approximateFunctionFromTable(ewaldScaleTable, r, FVEC(ewaldDXInv));','''if constexpr(S==5 || S==6 || S==7 || S==8) {
                const auto pref=chargeProd*inverseR;
                const FVEC x=r*FVEC(ewaldDXInv);
                const auto ix=min(floor(x),float(NUM_TABLE_POINTS));
                if constexpr(S==5){hold(x);hold(ix);hold(pref);hold(dEdR);continue;}
                FVEC a,b;
                gatherVecPair(ewaldScaleTable.data(),ix,a,b);
                if constexpr(S==6){hold(a);hold(b);hold(x);hold(ix);hold(pref);hold(dEdR);continue;}
                const auto t=x-FVEC(ix);
                const auto factor=(a-t*a)+t*b;
                if constexpr(S==7){hold(factor);hold(pref);hold(dEdR);continue;}
                dEdR+=pref*factor;
                hold(dEdR);continue;
            }
            if constexpr(S!=14) dEdR += chargeProd*inverseR*approximateFunctionFromTable(ewaldScaleTable, r, FVEC(ewaldDXInv));''')
before('// Accumulate energies.', 'if constexpr(S==9){hold(dEdR);continue;}')
before('float* const atomForce = forces+4*atom;', '''if constexpr(S==10)continue;
        if constexpr(S==11){hold(reduceToVec3(fx,fy,fz));continue;}''')
before('const auto& keys=neighborList->packedKeys(blockIndex);','if constexpr(S==17) stats[blockIndex].groups=neighborList->packedKeys(blockIndex).size();')
Path('stage.h').write_text(h)
s=(base/'kernel.cpp').read_text().replace('pool(2)','pool(4)').replace('force(2)','force(4)')
s=s[:s.index('    for(int b=0;b<list.getNumBlocks();b++)')]+s[s.index('    vector<AlignedArray<float>> force'):]
a=s.index('    MAKE(0);');b=s.index('    auto calc=')
labels='screen estimate newton1 invR_r lj charge_index gather interp combine scale i_force reduce full no_lj no_coul energy plugin counter'.split()
s=s[:a]+''.join(('    add(createCpuNonbondedForceVec(list));\n' if i==16 else f'    MAKE({i});\n') for i in range(18))+'    const vector<string> labels={'+','.join('"'+n+'"' for n in labels)+'};\n'+s[b:]
s=s.replace('id==14?', 'id==15?').replace('ref=evaluate(13)','ref=evaluate(16)').replace('for(int id:{7,8,9,12,14})','for(int id:{12,15,17})').replace('list.getBlockNeighbors(i)','list.packedKeys(i)')
s=s.replace('0,1,2,3,4,5,6,7,9,10,11,12,13,14,15,16,17,18,19',','.join(map(str,range(17))))
s=s.replace('r<21','r<31').replace('batch=8','batch=12').replace('ommdata/','archive/stage_')
s=s.replace('    ofstream out("archive/stage_times.csv");','    if(getenv("CHECK_ONLY")) return 0;\n    ofstream out("archive/stage_times.csv");')
Path('stages.cpp').write_text(s)
