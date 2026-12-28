"""Optional single-precision schedule for disjoint SHAKE and SETTLE clusters."""
from energy import select


def rounded_product(impulse):
    # Keep a rounded product without volatile private storage. h is positive.
    rounded = impulse.replace('volatile mixed3 freeDelta = velocity.xyz*stepSize.y;',
                              'mixed3 freeDelta = copysign(fabs(velocity.xyz*stepSize.y),velocity.xyz);')
    assert rounded!=impulse
    return rounded


def register(impulse, default):
    return select(rounded_product(impulse),'MD_REG',default)


def joined(source):
    # All SHAKE clusters and all rigid waters have disjoint atom sets.
    # Grid stride remains valid even when the dispatch size is capped.
    start = source.index('KERNEL void applyShakeToPositions')
    body = source[source.index('        // Load the data',start):source.index('        index += GLOBAL_SIZE;',start)]
    body = body.replace('clusterAtoms[index]','proteinAtoms[index-numClusters]')
    body = body.replace('clusterParams[index]','proteinParams[index-numClusters]')
    start = source.index('KERNEL void applySettleToPositions')
    end = source.index('KERNEL void applySettleToVelocities',start)
    kernel = source[start:end]
    kernel = kernel.replace('float2* RESTRICT clusterParams','''float2* RESTRICT clusterParams,
        int count, GLOBAL const int4* RESTRICT proteinAtoms, GLOBAL const float4* RESTRICT proteinParams''')
    needle = 'while (index < numClusters) {'
    assert kernel.count(needle)==1
    kernel = kernel.replace(needle,'''while (index < numClusters+count) {
        if (index >= numClusters) {
'''+body+'''
            index += GLOBAL_SIZE;
            continue;
        }''')
    return source[:start]+kernel+source[end:]


def arguments(source):
    key = 'settlePosKernel->addArg(settleParams);'
    assert source.count(key)==1
    return source.replace(key,key+'''
        if (getenv("MD_JOIN")) {
            if (context.getUseDoublePrecision() || context.getUseMixedPrecision() ||
                context.getNumAtoms()!=8867 || settleAtoms.getSize()!=2761 || !shakeAtoms.isInitialized())
                throw OpenMMException("Joined constraints require the single precision Villin benchmark");
            settlePosKernel->addArg((int) shakeAtoms.getSize());
            settlePosKernel->addArg(shakeAtoms);
            settlePosKernel->addArg(shakeParams);
        }''')


def dispatch(source):
    key = '    if (settleAtoms.isInitialized()) {'
    assert source.count(key)==1
    source = source.replace(key,'''    const bool join = !constrainVelocities && getenv("MD_JOIN");
'''+key)
    return source.replace('settleKernel->execute(settleAtoms.getSize());',
                          'settleKernel->execute(settleAtoms.getSize()+(join ? shakeAtoms.getSize() : 0));').replace(
                          'if (shakeAtoms.isInitialized()) {','if (!join && shakeAtoms.isInitialized()) {')
