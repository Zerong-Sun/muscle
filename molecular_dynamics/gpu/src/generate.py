"""Build source overrides only inside the scratch tree."""
from pathlib import Path
root=Path('omm/platforms')
cl=root/'opencl/src'
def emit(name,text):
    out=Path('gen')/name
    if not out.exists() or out.read_text()!=text:
        out.write_text(text)
for sub,cls,ext in [('opencl','OpenCLKernelSources','cl'),('common','CommonKernelSources','cc')]:
    d=root/sub/'src'
    files=sorted((d/'kernels').glob('*.'+ext))
    assert len(files)>5
    decl=''.join('static const std::string '+p.stem+';\n' for p in files)
    emit(cls+'.h',(d/(cls+'.h.in')).read_text().replace('@KERNEL_FILE_DECLARATIONS@',decl))
    body=(d/(cls+'.cpp.in')).read_text()
    for p in files:
        body+=f'const string {cls}::{p.stem} = R"mmcode({p.read_text()})mmcode";\n'
    emit(cls+'.cpp',body)
nb=(cl/'OpenCLNonbondedUtilities.cpp').read_text()
nb=nb.replace('0.1*cutoff','(getenv("SKIN") ? atof(getenv("SKIN")) : 0.1)*cutoff')
nb=nb.replace('if (useCutoff && context.getSIMDWidth() < 32)','if (useCutoff && (context.getSIMDWidth() < 32 || getenv("EARLY")))')
nb=nb.replace('forceThreadBlockSize = 256;', '''forceThreadBlockSize = getenv("WG") ? atoi(getenv("WG")) : 256;
        numForceThreadBlocks *= 256/forceThreadBlockSize;''')
nb=nb.replace('    if (context.getStepsSinceReorder() == 0', '''    if (getenv("TILES")) fprintf(stderr,"T,%u,%zu,%zu,%d\\n", pinnedCountMemory[0],interactingTiles.getSize(),exclusionTiles.getSize(),context.getStepsSinceReorder());
    if (context.getStepsSinceReorder() == 0''')
arr=(cl/'OpenCLArray.cpp').read_text()
for token,kind,size in [('buffer = new cl::Buffer','alloc','size'),('getQueue().enqueueWriteBuffer','up','elements'),('getQueue().enqueueReadBuffer','down','size')]:
    arr=arr.replace(token,f'if (getenv("TILES")) fprintf(stderr,"B,{kind},%s,%zu\\n",name.c_str(),(size_t){size}*elementSize);\n        '+token)
emit('OpenCLArray.cpp',arr)
# Transcribe the previously fitted binary32 coefficients. Only for this fixed PME setup.
import re, json
import joint, finite, precision
tables=json.loads(Path(__file__).with_name('coefficients.json').read_text())
def coeffs(variant,part):
    return tables[variant+'_'+part]
def chain(values,arg):
    expr=values[0]
    for val in values[1:]:
        expr=f'fma({expr},{arg},{val})'
    return expr
def square(vals,n):
    a,b,*v=vals
    return f'''const float z=fma({b},r2,r-{a});
    const float z2=z*z;
    const float value=fma({chain(v[n:],"z2")},z,{chain(v[:n],"z2")});'''
h=coeffs("hybrid","scale")
assert len(h)==12
ratio=f'const float factor=fma(r*r2,({chain(h[:6],"r2")})/({chain(h[6:],"r2")}),1.0f);'
dual=square(coeffs("dual","scale"),6)
pot=square(coeffs("hybrid","potential"),7)
raw=(root/'common/src/kernels/coulombLennardJones.cc').read_text()
# V5 square-root fit. Keep the same global potential and dispatch on the
# current r, independent of tile order, rebuilds, and previous positions.
def split_ewald(kind):
    path=Path(__file__).resolve().parents[1]/'diagnosis/results/v5/screen.cl'
    code=path.read_text().split('inline float far8(float r) {')[1].split('}')[0]
    assert code.count('fma(')==8
    far=code.replace('return v*v;', 'factor=v*v;')
    near=dual+'\n    factor=value*value;'
    if kind=='far8mask':
        return (near+ '\n    float slow=factor;\n    {' + far +
                '}\n    factor=select(slow,factor,-(int)(r>=0.5f && r<1.0f));')
    # Inactive lanes in wide also take the far branch. The original
    # includeInteraction cutoff still masks their force and energy.
    cond='r>=0.5f' if kind=='far8wide' else 'r>=0.5f && r<1.0f'
    return 'if ('+cond+') {'+far+'} else {\n    '+near+'\n    }'

def make_ewald(kind):
    formula=ratio if kind=='ratio' else dual+'\n    factor=value*value;'
    if kind.startswith('far8'):
        formula=split_ewald(kind)
    force='''    float factor;
    {
    '''+formula.replace('const float factor=', 'factor=')+'''
    }
    float erfcAlphaR=0.0f;
#ifdef INCLUDE_ENERGY
    {
    '''+pot+'''
    erfcAlphaR=value*value;
    }
#endif
'''
    if kind in joint.MODES:
        force=joint.formula(kind)
    if kind=="fp7":
        force=finite.formula()
    body=raw[:raw.index('    const real alphaR')]+raw[raw.index('#if HAS_COULOMB'):raw.index('#ifdef USE_DOUBLE_PRECISION')]+force+raw[raw.index('    real tempForce'):]
    return body.replace('(erfcAlphaR+alphaR*expAlphaRSqr*TWO_OVER_SQRT_PI)','factor')
calc=(root/'common/src/CommonCalcNonbondedForce.cpp').read_text()
code='string pairCode=CommonKernelSources::coulombLennardJones;\n'
for kind in ['ratio','dual','far8','far8mask','far8wide',*joint.MODES,'fp7']:
    text=make_ewald(kind)
    emit(kind+'.cl',text)
    code+=f'''    if (getenv("EW") && string(getenv("EW"))=="{kind}") {{
        if (nonbondedMethod!=PME || fabs(alpha-3.12341327434)>1e-8 || fabs(force.getCutoffDistance()-1.0)>1e-8 || cc.getUseDoublePrecision() || cc.getUseMixedPrecision())
            throw OpenMMException("Only the fixed single-precision Villin benchmark is supported");
        pairCode=R"mmcode({text})mmcode";
    }}
'''
calc=calc.replace('string source = cc.replaceStrings(CommonKernelSources::coulombLennardJones, defines);',code+'    string source = cc.replaceStrings(pairCode, defines);')
emit('CommonCalcNonbondedForce.cpp',precision.mesh(calc,(root/'common/src/kernels/pme.cc').read_text()))
emit('BondedUtilities.cpp',precision.bonded((root/'common/src/BondedUtilities.cpp').read_text()))
# Test a conservative per-atom bound before the 32 exact distances.
geom=(cl/'kernels/findInteractingBlocks.cl').read_text()
needle='if (atom2 < NUM_ATOMS) {'
geom=geom.replace(needle,'''real3 offsetY=pos2-blockCenterX.xyz;
#ifdef USE_PERIODIC
                    if (!singlePeriodicCopy) { APPLY_PERIODIC_TO_DELTA(offsetY) }
#endif
                    real3 gap=fmax(fabs(offsetY)-blockSizeX.xyz,(real3)(0));
                    if (atom2 < NUM_ATOMS && dot(gap,gap) <= PADDED_CUTOFF_SQUARED+0.0001f) {''',1)
nb=nb.replace('int groupSize = (deviceIsCpu', 'if(getenv("BOX")) file=R"mmcode('+geom+')mmcode";\n        int groupSize = (deviceIsCpu')
# Track actual rebuild flags only in a separate diagnostics run.
nb=nb.replace('        downloadCountEvent.wait();','''        downloadCountEvent.wait();
        if(getenv("FLAGS")) {
            int rebuild=0;
            rebuildNeighborList.download(&rebuild);
            fprintf(stderr,"R,%d\\n",rebuild);
        }''')
# The list contains 0..8866 plus sentinel 8867. Match both producers and consumer.
nb=nb.replace('interactingAtoms.initialize<cl_int>', '''if (getenv("NARROW") && (context.getNumAtoms()!=8867 || deviceIsCpu))
            throw OpenMMException("16-bit producer/consumer tested only on Villin GPU");
        if (getenv("NARROW")) interactingAtoms.initialize<cl_ushort>(context, OpenCLContext::TileSize*maxTiles, "interactingAtoms");
        else interactingAtoms.initialize<cl_int>''')
nb=nb.replace('int groupSize = (deviceIsCpu', '''if (getenv("NARROW")) file=context.replaceStrings(file,{{"unsigned int* restrict interactingAtoms","ushort* restrict interactingAtoms"},{"unsigned int* interactingAtoms","ushort* interactingAtoms"}});
        int groupSize = (deviceIsCpu''')
nb=nb.replace('cl::Program program = context.createProgram(context.replaceStrings(kernelSource, replacements), defines);','''string impl = kernelSource;
    if (getenv("NARROW")) impl=context.replaceStrings(impl,{{"const int* restrict interactingAtoms","const ushort* restrict interactingAtoms"}});
    cl::Program program = context.createProgram(context.replaceStrings(impl, replacements), defines);''')
# One compensated quotient, d/h = q + (d-q*h)/h. Keep the positions unchanged in part 2.
common=(root/'common/src/CommonKernels.cpp').read_text()
verlet=(root/'common/src/kernels/verlet.cc').read_text()
original=next(line for line in verlet.splitlines() if 'delta.x*correction' in line)
fixed=verlet.replace(original,'''            mixed3 q = delta.xyz*oneOverDt;
            mixed3 residual = fma(-q,(mixed3)(stepSize.y),delta.xyz);
            velocity.xyz = fma(residual,(mixed3)(oneOverDt),q);''')
import energy, schedule, origin
choice=energy.select(fixed,'RESIDUAL','CommonKernelSources::verlet')
choice=energy.select(energy.impulse(verlet,original),'MD_IMPULSE',choice)
choice=schedule.register(energy.impulse(verlet,original),choice)
carry=origin.feedback(schedule.rounded_product(energy.impulse(verlet,original)))
choice=energy.select(carry,'MD_CARRY',choice)
choice=energy.select(precision.sync(carry),'MD_SYNC',choice)
common=common.replace('cc.compileProgram(CommonKernelSources::verlet);','cc.compileProgram('+choice+');',1)
emit('CommonKernels.cpp',precision.observe(origin.kernels(common)))
emit('OpenCLContext.cpp',origin.buffers((cl/'OpenCLContext.cpp').read_text()))
emit('ComputeContext.cpp',origin.centered((root/'common/src/ComputeContext.cpp').read_text()))
# Separate local xyz accumulators from read-mostly parameters. Keep all barriers and rotations.
layout=(cl/'kernels/nonbonded.cl').read_text().replace('real fx, fy, fz;','').replace('real padding;','')
layout=layout.replace('__local AtomData localData','__local real4 partial[FORCE_WORK_GROUP_SIZE];\n    __local AtomData localData')
layout=re.sub(r'localData\[([^\]]+)\]\.f([xyz])',r'partial[\1].\2',layout)
nb=nb.replace('string impl = kernelSource;', '''string impl = kernelSource;
    if (getenv("PACK")) impl=R"mmcode('''+layout+''')mmcode";
    if (getenv("UNROLL")) impl=context.replaceStrings(impl,{{"for (j = 0; j < TILE_SIZE; j++)", "#pragma unroll 4\\nfor (j = 0; j < TILE_SIZE; j++)"}});''')
kahan=energy.compensated((cl/'kernels/nonbonded.cl').read_text())
nb=nb.replace('string impl = kernelSource;', 'string impl = kernelSource;\n    if (getenv("MD_KAHAN")) impl=R"mmcode('+kahan+')mmcode";')
from motion import patch
emit('OpenCLNonbondedUtilities.cpp',precision.direct(patch(nb,(cl/'kernels/findInteractingBlocks.cl').read_text(),
                                          (cl/'kernels/nonbonded.cl').read_text()),(cl/'kernels/nonbonded.cl').read_text()))
# Enforce zero net SETTLE constraint impulse with one common translation for all three atoms.
it=(root/'common/src/IntegrationUtilities.cpp').read_text()
settle=(root/'common/src/kernels/integrationUtilities.cc').read_text()
settle=settle.replace('xp0.x = xcom + xa3;', '''mixed3 old0=xp0.xyz, old1=xp1.xyz, old2=xp2.xyz;
        xp0.x = xcom + xa3;''',1).replace('posDelta[atoms.x] = xp0;', '''mixed3 dr=((old0-xp0.xyz)*m0+(old1-xp1.xyz)*m1+(old2-xp2.xyz)*m2)*invTotalMass;
        xp0.xyz+=dr;
        xp1.xyz+=dr;
        xp2.xyz+=dr;
        posDelta[atoms.x] = xp0;''',1)
choice=energy.select(settle,'CENTER','CommonKernelSources::integrationUtilities')
choice=energy.select(energy.torque(settle),'MD_TORQUE',choice)
choice=energy.select(schedule.joined(energy.torque(settle)),'MD_JOIN',choice)
corrected=origin.bonds(schedule.joined(energy.torque(settle)))
choice=energy.select(corrected,'MD_BOND',choice)
choice=energy.select(precision.constraints(corrected),'MD_TIGHT',choice)
polished=precision.polish(corrected)
choice=energy.select(polished,'MD_POLISH',choice)
choice=energy.select(precision.constraints(polished),'MD_POLISH_TIGHT',choice)
it=origin.args(schedule.arguments(it))
emit('OpenCLIntegrationUtilities.cpp',schedule.dispatch((cl/'OpenCLIntegrationUtilities.cpp').read_text()))
it=it.replace('context.compileProgram(CommonKernelSources::integrationUtilities, defines);','context.compileProgram('+choice+', defines);')
emit('IntegrationUtilities.cpp',it)
