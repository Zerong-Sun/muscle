"""One delayed bit per 32x32 tile, one sticky activation flag per outer list."""
from pathlib import Path

def adapt(nb, kernel, force, replace):
    marker = 'if (getenv("NARROW")) file='
    nb = replace(nb,'interactionCount.initialize<cl_uint>(context, 1,',
                 'interactionCount.initialize<cl_uint>(context, getenv("TIER") ? 2 : 1,')
    nb = replace(nb,'interactionCount.upload(count);','''if (getenv("TIER")) {
            vector<cl_uint> both(2, 0);
            interactionCount.upload(both);
        } else interactionCount.upload(count);''')
    nb = replace(nb,'if (getenv("MOTION")) padding = 0.20;', '''if (getenv("MOTION")) padding = 0.20;
    if (getenv("TIER")) padding = (string(getenv("TIER"))=="long" || string(getenv("TIER")).find("fusel")==0) ? 0.30 : 0.25;''')
    kernel = replace(kernel,'real radius = v.w > 0.5f ? 0.060f : 0.019f;', '''real radius = v.w > 0.5f ? OUTER_H : OUTER_M;
    real inner = v.w > 0.5f ? INNER_H : INNER_M;
    if (dot(shift,shift) > inner*inner) shift = (real3)(0);''')
    # On reuse, an inner escape promotes the whole list. On rebuild,
    # the new center shift is bounded by the inner radius for every atom.
    kernel = replace(kernel,'if (dot(delta.xyz,delta.xyz) > oldPositions[i].w*oldPositions[i].w)', '''real inner = oldPositions[i].w > 0.04f ? INNER_H : INNER_M;
        if (dot(delta.xyz,delta.xyz) > inner*inner)
            atomic_xchg(&interactionCount[1], 1u);
        if (dot(delta.xyz,delta.xyz) > oldPositions[i].w*oldPositions[i].w)''')
    kernel = replace(kernel,'__global real4* sortedCenters, __global real4* sortedSizes',
                     '__global real4* sortedCenters, __global real4* sortedSizes, __global uint* counts')
    kernel = replace(kernel,'if (!rebuild[0]) return;', '''if (!rebuild[0]) return;
    if (get_local_id(0)==0) counts[1]=0;''')
    nb = replace(nb,'kernels.computeSortKeysKernel.setArg<cl::Buffer>(7, sortedBlockBoundingBox.getDeviceBuffer());',
                '''kernels.computeSortKeysKernel.setArg<cl::Buffer>(7, sortedBlockBoundingBox.getDeviceBuffer());
                if (getenv("TIER")) kernels.computeSortKeysKernel.setArg<cl::Buffer>(8, interactionCount.getDeviceBuffer());''')
    kernel = replace(kernel,'__global uint* counts\n#endif', """__global uint* counts
#ifdef FUSE_LEVEL
        , __global const real4* position, __global const real4* previous, int forced
#endif
#endif""")
    kernel = replace(kernel, '__global const int* rebuild,', '__global int* rebuild,')
    kernel = replace(kernel,'    if (!rebuild[0]) return;', """
#ifdef FUSE_LEVEL
    // One workgroup checks displacements and ranks keys. Only two bits are
    // communicated. The rebuild bit overrides the one-way promotion bit.
    __local uint decision;
    if (!get_local_id(0)) decision = forced ? 2u : 0u;
    barrier(CLK_LOCAL_MEM_FENCE);
    uint flags = 0;
    if (!forced) for (int i=get_local_id(0); i<NUM_ATOMS; i+=get_local_size(0)) {
        real4 old = previous[i];
        real3 d = position[i].xyz-old.xyz;
        real r2 = dot(d,d);
        real low = old.w>0.04f ? INNER_H : INNER_M;
        flags |= (r2>low*low) | ((r2>old.w*old.w)<<1);
    }
    if (flags) atomic_or(&decision, flags);
    barrier(CLK_LOCAL_MEM_FENCE);
    if (!get_local_id(0)) {
        if (decision&2) { rebuild[0]=1; counts[0]=0; }
        else if (decision&1) counts[1]=1;
    }
    if (!(decision&2)) return;
#else
    if (!rebuild[0]) return;
#endif""")
    nb=replace(nb,'context.executeKernel(kernels.sortBoxDataKernel, context.getNumAtoms());', """
    if (getenv("TIER") && string(getenv("TIER")).find("fuse")==0) {
        kernels.computeSortKeysKernel.setArg<cl::Buffer>(9, context.getPosq().getDeviceBuffer());
        kernels.computeSortKeysKernel.setArg<cl::Buffer>(10, oldPositions.getDeviceBuffer());
        kernels.computeSortKeysKernel.setArg<cl_int>(11, forceRebuildNeighborList);
    }
    else context.executeKernel(kernels.sortBoxDataKernel, context.getNumAtoms());""")
    a = kernel.index('__kernel void findBlocksWithInteractions')
    e = kernel.index('#else\n// This is the old implementation',a)
    code = kernel[a:e]
    code = replace(code,'__local int workgroupBuffer[BUFFER_SIZE*(GROUP_SIZE/32)];',
                   '__local volatile ushort workgroupBuffer[2*BUFFER_SIZE*(GROUP_SIZE/32)];')
    code = replace(code,'__local int* buffer = workgroupBuffer+BUFFER_SIZE*(warpStart/32);',
                   '__local volatile ushort* buffer = workgroupBuffer+2*BUFFER_SIZE*(warpStart/32);')
    code = replace(code,'volatile short2 atomCountBuffer','volatile uint2 atomCountBuffer')
    code = replace(code,'int neighborsInBuffer = 0;', 'uint counts = 0;')
    code = replace(code,'bool interacts = false;', 'bool interacts = false, early = false;')
    code = replace(code,'interacts |= dot(delta,delta) <= limit*limit;', '''real dist = dot(delta,delta);
                                interacts |= dist <= limit*limit;
                                real low = 1.00002f + (pos2.w>0.04f ? INNER_H : INNER_M)
                                           + (posBuffer[warpStart+j].w>0.04f ? INNER_H : INNER_M);
                                early |= dist <= low*low;''',2)
    code = replace(code,'(interacts ? 1 : 0)','(early ? 1u : (interacts ? 65536u : 0u))')
    i = code.index('                    // Add any interacting atoms')
    j = code.index('                else {\n                    SYNC_WARPS;',i)
    call = 'flushLevels(buffer, counts, x, %d, tileStartIndex, interactionCount, interactingTiles, interactingAtoms, maxTiles)'
    code = code[:i]+'''                    uint index = counts+atomCountBuffer[get_local_id(0)].y;
                    if (interacts)
                        buffer[(early ? (index&65535) : BUFFER_SIZE+(index>>16))-1] = atom2;
                    counts += atomCountBuffer[warpStart+31].y;
                    SYNC_WARPS;
                    if ((counts+31u*65537u)&(256u*65537u))
                        counts = '''+(call%0)+''';
                }
'''+code[j:]
    i = code.index('        // If we have a partially filled buffer')
    j = code.index('    // Record the positions',i)
    code = code[:i]+'        '+(call%1)+';\n    }\n\n'+code[j:]
    extra = Path(__file__).with_name('tiers.cl').read_text()
    kernel = kernel[:a]+extra+code+kernel[e:]
    nb = replace(nb,marker,'''if (getenv("TIER")) {
            if (!getenv("MOTION") || !getenv("LOCAL_RANK") || !getenv("NARROW") ||
                getenv("HALVES") || getenv("PACK") || getenv("UNROLL"))
                throw OpenMMException("TIER requires narrow motion rank only");
            string mode(getenv("TIER"));
            if (mode.find("fuse")==0) defines["FUSE_LEVEL"]="1";
            defines["OUTER_H"] = (mode=="long" || mode.find("fusel")==0) ? "0.112f" : "0.090f";
            defines["OUTER_M"] = (mode=="long" || mode.find("fusel")==0) ? "0.035f" : "0.028f";
            defines["INNER_H"] = mode=="short" ? "0.042f" : "0.060f";
            defines["INNER_M"] = mode=="short" ? "0.013f" : "0.019f";
            file=R"mmcode('''+kernel+''')mmcode";
        }
        '''+marker)
    marker='if (getenv("NARROW")) impl='
    force=replace(force,'x = tiles[pos];','''uint header = tiles[pos];
#ifndef TIER_ALL
        if ((header&512) && !interactionCount[1]) {
            pos++;
            continue;
        }
#endif
        x = header&511;''')
    return replace(nb,marker,'''if (getenv("TIER")) {
        if (string(getenv("TIER"))=="full" || string(getenv("TIER")).find("all")!=string::npos) defines["TIER_ALL"]="1";
        impl=R"mmcode('''+force+''')mmcode";
    }
    '''+marker)
