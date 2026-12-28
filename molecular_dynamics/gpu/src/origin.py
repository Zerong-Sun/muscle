"""V11 controls on the fixed V10F Villin plugin. No stock paths are selected by default."""
from energy import select

# Keys are independent. A missing MD_CM means the original every-step operation.
VARIANTS = {
    'bond100': dict(MD_BOND='1',MD_CARRY='1',MD_CM='100'),
    'bond': dict(MD_BOND='1',MD_CARRY='1'),
    'both100': dict(MD_CENTRAL='1',MD_CARRY='1',MD_CM='100'),
    'all100': dict(MD_BOND='1',MD_CENTRAL='1',MD_CARRY='1',MD_CM='100'),
    'cm100': dict(MD_CM='100'),
    'nocm': dict(MD_CM='0'),
    'carry': dict(MD_CARRY='1'),
    'carry100': dict(MD_CARRY='1',MD_CM='100'),
    'central': dict(MD_CENTRAL='1'),
    'central100': dict(MD_CENTRAL='1',MD_CM='100'),
}


def once(source,old,new):
    if source.count(old)!=1:
        raise ValueError(old)
    return source.replace(old,new)


def buffers(source):
    key = 'velm.initialize<mm_float4>(*this, paddedNumAtoms, "velm");'
    return once(source,key, key+'''
            if (getenv("MD_CARRY"))
                posqCorrection.initialize<mm_float4>(*this, paddedNumAtoms, "writebackError");''')


def feedback(registered,choice=None):
    """Kahan update of position only. Key by original index across atom reorder."""
    start = registered.index('KERNEL void integrateVerletPart2')
    part = registered[start:]
    key = 'GLOBAL const mixed4* RESTRICT posDelta'
    part = once(part,key,key+''', GLOBAL real4* RESTRICT debt, GLOBAL const int* RESTRICT atomIndex''')
    part = once(part,'''pos.x += delta.x;
            pos.y += delta.y;
            pos.z += delta.z;''','''int logical = atomIndex[index];
            real3 y = delta.xyz+debt[logical].xyz;
            real3 next = pos.xyz+y;
            debt[logical] = (real4)(y-(next-pos.xyz),0.0f);
            pos.xyz = next;''')
    kernel = registered[:start]+part
    return kernel if choice is None else select(kernel,'MD_CARRY',choice)


def kernels(source):
    # Context lifetime, zeroed on coordinate upload. This experimental path is
    # for uninterrupted runs. Reject checkpointing rather than silently lose debt.
    source = once(source,'    for (auto& offset : cc.getPosCellOffsets())\n        offset = mm_int4(0, 0, 0, 0);',
                  '''    if (getenv("MD_CARRY"))
        cc.clearBuffer(cc.getPosqCorrection());
    for (auto& offset : cc.getPosCellOffsets())
        offset = mm_int4(0, 0, 0, 0);''')
    for op in ['createCheckpoint','loadCheckpoint']:
        k = source.index('{',source.index('void CommonUpdateStateDataKernel::'+op+'('))+1
        source = source[:k]+'''
    if (getenv("MD_CARRY"))
        throw OpenMMException("Writeback experiment does not support checkpoints");'''+source[k:]
    start = source.index('void CommonIntegrateVerletStepKernel::execute')
    end = source.index('double CommonIntegrateVerletStepKernel::computeKineticEnergy',start)
    key = 'kernel2->addArg(integration.getPosDelta());'
    part = once(source[start:end],key,key+'''
        if (getenv("MD_CARRY")) {
            kernel2->addArg(cc.getPosqCorrection());
            kernel2->addArg(cc.getAtomIndexArray());
        }''')
    source = source[:start]+part+source[end:]
    key = 'void CommonRemoveCMMotionKernel::execute(ContextImpl& context) {'
    return once(source,key,key+'''
    if (const char* interval = getenv("MD_CM")) {
        if (interval[0]=='0' || cc.getStepCount()%frequency != 0)
            return;
    }''')


def centered(source):
    """Use a cell centered on zero at molecular reorder. Offset bookkeeping unchanged."""
    start = source.index('void ComputeContext::reorderAtomsImpl()')
    end = source.index('void ComputeContext::addReorderListener',start)
    part = source[start:end]
    part = once(part,'    Real minx = oldPosq', '''    const bool centered = getenv("MD_CENTRAL") && getStepCount()>0;
    Real minx = oldPosq''')
    key = 'maxz = periodicBoxZ[2];'
    part = once(part,key,key+'''
        if (centered) {
            minx = -(maxx *= 0.5);
            miny = -(maxy *= 0.5);
            minz = -(maxz *= 0.5);
        }''')
    for i,axis in enumerate('xyz'):
        old = f'floor(center.{axis}*invPeriodicBoxSize[{i}])'
        part = once(part,old,f'floor(center.{axis}*invPeriodicBoxSize[{i}]+(centered ? 0.5 : 0.0))')
    return source[:start]+part+source[end:]


def bonds(source):
    """Use differential xyz debts when forming bond vectors, only on V10F's joined path."""
    start = source.index('KERNEL void applySettleToPositions')
    end = source.index('KERNEL void applySettleToVelocities',start)
    part = source[start:end]
    args = 'GLOBAL const float4* RESTRICT proteinParams'
    part = once(part,args,args+''',
        GLOBAL const real4* RESTRICT debt, GLOBAL const int* RESTRICT atomIndex''')
    key = 'mixed rij1sq ='
    part = once(part,key,'''mixed3 err0 = debt[atomIndex[atoms.x]].xyz;
        rij1 += err0-debt[atomIndex[atoms.y]].xyz;
        if (atoms.z != -1) rij2 += err0-debt[atomIndex[atoms.z]].xyz;
        if (atoms.w != -1) rij3 += err0-debt[atomIndex[atoms.w]].xyz;
        '''+key)
    key = 'mixed xb0 = apos1.x-apos0.x;'
    part = once(part,key,'''mixed3 correction0 = debt[atomIndex[atoms.x]].xyz;
        mixed3 diff1 = debt[atomIndex[atoms.y]].xyz-correction0;
        mixed3 diff2 = debt[atomIndex[atoms.z]].xyz-correction0;
        '''+key)
    for i in (1,2):
        for axis in 'xyz':
            term = f'apos{i}.{axis}-apos0.{axis}'
            part = once(part,term,f'({term})+diff{i}.{axis}')
    part = once(part,'mixed3 u=apos1.xyz-apos0.xyz, v=apos2.xyz-apos0.xyz;',
                'mixed3 u=(mixed3)(xb0,yb0,zb0), v=(mixed3)(xc0,yc0,zc0);')
    return source[:start]+part+source[end:]


def args(source):
    key = 'settlePosKernel->addArg(shakeParams);'
    return once(source,key,key+'''
            if (getenv("MD_BOND")) {
                settlePosKernel->addArg(context.getPosqCorrection());
                settlePosKernel->addArg(context.getAtomIndexArray());
            }''')
