"""Opt-in OpenCL experiments for the pinned Villin system, SIMD width 32."""


def replace(s, before, after, count=1):
    if s.count(before) != count:
        raise ValueError(f'unexpected OpenMM source near {before!r}')
    return s.replace(before, after)


def patch(nb, kernel, force):
    # Run the displacement test first. Only on rebuild, rank the 278
    # unique (size bin, block ID) keys and scatter the bounds in one group.
    kernel = replace(kernel, 'int numSizes) {', '''int numSizes
#ifdef LOCAL_RANK
        , __global const int* rebuild, __global const real4* centers,
        __global real4* sortedCenters, __global real4* sortedSizes
#endif
        ) {
#ifdef LOCAL_RANK
    if (!rebuild[0]) return;
#endif''')
    a = kernel.index('    for (int i = get_global_id', kernel.index('__kernel void sortBoxData'))
    b = kernel.index('    // Also check', a)
    kernel = kernel[:a]+'#ifndef LOCAL_RANK\n'+kernel[a:b]+'#endif\n'+kernel[b:]
    kernel = replace(kernel, '    int numSizeBins = 20;', '''
#ifdef LOCAL_RANK
    __local uint keys[NUM_BLOCKS];
#endif
    int numSizeBins = 20;''')
    store = '        sortedBlocks[i] = (((unsigned int) bin)<<BIN_SHIFT) + i;'
    kernel = replace(kernel, store+'\n    }', '''
#ifdef LOCAL_RANK
        keys[i] = (((uint) bin)<<BIN_SHIFT) + i;
#else
'''+store+'''
#endif
    }
#ifdef LOCAL_RANK
    barrier(CLK_LOCAL_MEM_FENCE);
    for (int i = get_local_id(0); i < NUM_BLOCKS; i += get_local_size(0)) {
        uint key = keys[i], rank = 0;
        for (int k = 0; k < NUM_BLOCKS; ++k)
            rank += (keys[k] < key);
        sortedBlocks[rank] = key;
        sortedCenters[rank] = centers[i];
        sortedSizes[rank] = blockBoundingBox[i];
    }
#endif''')
    # oldPositions stores the *same* predicted sphere that was used for
    # construction. Guard before forces, including after an unexpected kick.
    kernel = '''
#ifdef MOTION
inline real4 sphere(real4 p, real4 v) {
    real3 shift = 0.004f*v.xyz;
    real radius = v.w > 0.5f ? 0.060f : 0.019f;
    // Ensure the sphere contains the initial point. Its reach from p
    // is <= 0.094 nm, below the broad phase budget of 0.10 nm.
    if (dot(shift,shift) > 0.034f*0.034f) shift = (real3)(0);
    if (dot(shift,shift) > radius*radius) shift = (real3)(0);
    return (real4)(p.xyz+shift, radius);
}
#endif
''' + kernel
    kernel = replace(kernel, '        if (delta.x*delta.x + delta.y*delta.y + delta.z*delta.z > 0.25f*PADDING*PADDING)', '''
#ifdef MOTION
        if (dot(delta.xyz,delta.xyz) > oldPositions[i].w*oldPositions[i].w)
#else
        if (delta.x*delta.x + delta.y*delta.y + delta.z*delta.z > 0.25f*PADDING*PADDING)
#endif''')
    head, rest = kernel.split('#if SIMD_WIDTH <= 32')
    body, tail = rest.split('// This is the old implementation')
    body = replace(body, '__global const int* restrict rebuildNeighborList', '''__global const int* restrict rebuildNeighborList
#ifdef MOTION
        , __global const real4* restrict velocities
#endif''')
    body = replace(body, '__local real3 posBuffer[GROUP_SIZE];', '__local real4 posBuffer[GROUP_SIZE];')
    body = replace(body, 'real3 pos1 = posq[x*TILE_SIZE+indexInWarp].xyz;', '''
        int atom1 = x*TILE_SIZE+indexInWarp;
        real4 pos1 = posq[atom1];
#ifdef MOTION
        pos1 = sphere(pos1, velocities[atom1]);
#endif''')
    body = replace(body, 'real3 pos2 = posq[atom2].xyz;', '''real4 pos2 = posq[atom2];
#ifdef MOTION
                    pos2 = sphere(pos2, velocities[atom2]);
#endif''')
    body = replace(body, 'real3 delta = pos2-posBuffer[warpStart+j];',
                   'real3 delta = pos2.xyz-posBuffer[warpStart+j].xyz;', 2)
    test = 'interacts |= (delta.x*delta.x+delta.y*delta.y+delta.z*delta.z < PADDED_CUTOFF_SQUARED);'
    body = replace(body, test, '''
#ifdef MOTION
                                real limit = 1.00002f+pos2.w+posBuffer[warpStart+j].w;
                                interacts |= dot(delta,delta) <= limit*limit;
#else
                                '''+test+'''
#endif''', 2)
    body = replace(body, 'oldPositions[i] = posq[i];', '''
#ifdef MOTION
        oldPositions[i] = sphere(posq[i], velocities[i]);
#else
        oldPositions[i] = posq[i];
#endif''')
    file = head+'#if SIMD_WIDTH <= 32'+body+'// This is the old implementation'+tail
    original = file
    from halves import adapt
    nb, file = adapt(nb, file, force, replace)
    nb = replace(nb, '    return cutoff+padding;', '''    if (getenv("MOTION")) padding = 0.20;
    return cutoff+padding;''')
    sort = 'context.executeKernel(kernels.computeSortKeysKernel, context.getNumAtomBlocks());'
    nb = replace(nb, sort, 'if (!getenv("LOCAL_RANK")) '+sort)
    sort = 'blockSorter->sort(sortedBlocks);'
    nb = replace(nb, sort, 'if (!getenv("LOCAL_RANK")) '+sort)
    check = 'context.executeKernel(kernels.sortBoxDataKernel, context.getNumAtoms());'
    nb = replace(nb, check, check+'''
    if (getenv("LOCAL_RANK")) context.executeKernel(kernels.computeSortKeysKernel, 256, 256);''')
    arg = 'kernels.computeSortKeysKernel.setArg<cl_int>(3, numBlockSizes);'
    nb = replace(nb, arg, arg+'''
            if (getenv("LOCAL_RANK")) {
                kernels.computeSortKeysKernel.setArg<cl::Buffer>(4, rebuildNeighborList.getDeviceBuffer());
                kernels.computeSortKeysKernel.setArg<cl::Buffer>(5, blockCenter.getDeviceBuffer());
                kernels.computeSortKeysKernel.setArg<cl::Buffer>(6, sortedBlockCenter.getDeviceBuffer());
                kernels.computeSortKeysKernel.setArg<cl::Buffer>(7, sortedBlockBoundingBox.getDeviceBuffer());
            }''')
    key = 'if (getenv("NARROW")) file='
    nb = replace(nb, key, '''if (getenv("MOTION") || getenv("LOCAL_RANK")) {
            if (deviceIsCpu || context.getSIMDWidth()!=32 || context.getNumAtoms()!=8867 ||
                context.getUseDoublePrecision() || context.getUseMixedPrecision() ||
                !usePeriodic || context.getBoxIsTriclinic() || maxCutoff!=1.0 || !usePadding || getenv("BOX"))
                throw OpenMMException("Motion and rank require the fixed Villin GPU benchmark");
            if (getenv("MOTION")) defines["MOTION"]="1";
            if (getenv("LOCAL_RANK")) defines["LOCAL_RANK"]="1";
            file=R"mmcode('''+file+''')mmcode";
        }
        '''+key)
    arg = 'kernels.findInteractingBlocksKernel.setArg<cl::Buffer>(17, oldPositions.getDeviceBuffer());'
    nb = replace(nb, arg, arg+'''
            if (getenv("MOTION")) kernels.findInteractingBlocksKernel.setArg<cl::Buffer>(19, context.getVelm().getDeviceBuffer());''')
    from tiers import adapt as add_tiers
    from round_mask import adapt as add_rounds
    return add_rounds(add_tiers(nb, original, force, replace), original, force, replace)
