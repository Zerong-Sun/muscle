"""Experimental 16+16 packing for the pinned 32-lane Villin OpenCL benchmark."""
from pathlib import Path


def adapt(nb, kernel, force, replace):
    # Keep existing generated programs unchanged when the experiment is disabled.
    marker = 'if (getenv("NARROW")) file='
    nb = replace(nb, marker, '''if (getenv("HALVES")) {
            if (!getenv("MOTION") || !getenv("NARROW") || !getenv("LOCAL_RANK") ||
                getenv("PACK") || getenv("BOX") || getenv("UNROLL") ||
                context.getNumAtomBlocks()>512)
                throw OpenMMException("HALVES requires the fixed narrow motion rank configuration");
            defines["HALVES"]="1";
            if (string(getenv("HALVES"))=="fast") defines["PACK_COUNTS"]="1";
        }
        '''+marker)
    marker = 'if (getenv("NARROW")) impl='
    head, body = force.split('    // Second loop:')
    body = replace(body, 'x = tiles[pos];', '''uint header = tiles[pos];
        x = header & 511;
        uint rounds = (header & 512) ? 16 : 32;
#ifdef CHECK_ALL
        rounds = 32;
#endif''')
    # Both control and test traverse two disjoint cyclic matchings.
    # They differ only in the number of matchings actually executed.
    body = replace(body, '''unsigned int tj = tgx;
                for (j = 0; j < TILE_SIZE; j++) {''', '''for (uint part = 0; part < rounds; part += 16) {
                    uint base16 = (tgx^part)&16;
                    for (j = 0; j < 16; j++) {
                        uint tj = base16+((tgx+j)&15);''', 2)
    body = replace(body, '                    tj = (tj + 1) & (TILE_SIZE - 1);\n', '                    }\n', 2)
    force = head+'    // Second loop:'+body
    nb = replace(nb, marker, '''if (getenv("HALVES")) {
        impl=R"mmcode('''+force+''')mmcode";
        if (string(getenv("HALVES"))=="full") defines["CHECK_ALL"]="1";
    }
    '''+marker)

    a = kernel.index('#define BUFFER_SIZE 256')
    b = kernel.index('__kernel void findBlocksWithInteractions', a)
    e = kernel.index('#else\n// This is the old implementation', b)
    source = kernel[b:e]
    source = replace(source, '__local int workgroupBuffer[BUFFER_SIZE*(GROUP_SIZE/32)];',
                     '__local volatile ushort workgroupBuffer[3*BUFFER_SIZE*(GROUP_SIZE/32)];')
    source = replace(source, 'volatile short2 atomCountBuffer','volatile uint2 atomCountBuffer')
    source = replace(source, '__local int* buffer = workgroupBuffer+BUFFER_SIZE*(warpStart/32);',
                     '__local volatile ushort* buffer = workgroupBuffer+3*BUFFER_SIZE*(warpStart/32);')
    source = replace(source, 'int neighborsInBuffer = 0;', '''
#ifdef PACK_COUNTS
        uint packedCounts = 0;
#else
        uint3 counts = 0;
#endif''')
    source = replace(source, 'bool interacts = false;', 'uint interacts = 0;')
    source = replace(source, 'interacts |= dot(delta,delta) <= limit*limit;',
                     'interacts |= (uint)(dot(delta,delta) <= limit*limit) << (j/16);', 2)
    # Three parallel prefix sums in one word. No field can exceed 32.
    source = replace(source, '(interacts ? 1 : 0)', '(interacts ? (1u << (10*(interacts-1))) : 0u)')
    i = source.index('                    // Add any interacting atoms')
    j = source.index('                else {\n                    SYNC_WARPS;',i)
    call = 'flushHalves(buffer, counts, x, %d, tileStartIndex, interactionCount, interactingTiles, interactingAtoms, maxTiles)'
    source = source[:i]+'''                    if (interacts) {
                        uint bucket = interacts-1;
                        uint prefix = atomCountBuffer[get_local_id(0)].y;
#ifdef PACK_COUNTS
                        uint slot = ((packedCounts+prefix)>>(10*bucket)&1023)-1;
#else
                        uint slot = counts[bucket]+((prefix>>(10*bucket))&1023)-1;
#endif
                        buffer[bucket*BUFFER_SIZE+slot] = atom2;
                    }
                    uint totals = atomCountBuffer[warpStart+31].y;
#ifdef PACK_COUNTS
                    packedCounts += totals;
                    SYNC_WARPS;
                    // Each count <=256. Bit 8 of count+31 flags a full queue.
                    const uint ones = 1u+(1u<<10)+(1u<<20);
                    if ((packedCounts+31u*ones)&(256u*ones)) {
                        uint3 counts = (uint3)(packedCounts&1023,(packedCounts>>10)&1023,packedCounts>>20);
                        counts = '''+(call%0)+''';
                        packedCounts = counts.z<<20;
                    }
#else
                    counts += (uint3)(totals&1023,(totals>>10)&1023,totals>>20);
                    SYNC_WARPS;
                    if (any(counts > (uint3)(BUFFER_SIZE-32)))
                        counts = '''+(call%0)+''';
#endif
                }
'''+source[j:]
    i = source.index('        // If we have a partially filled buffer')
    j = source.index('    // Record the positions',i)
    source = source[:i]+'''
#ifdef PACK_COUNTS
        uint3 counts = (uint3)(packedCounts&1023,(packedCounts>>10)&1023,packedCounts>>20);
#endif
        '''+(call%1)+';\n    }\n\n'+source[j:]
    extra = Path(__file__).with_name('halves.cl').read_text()
    return nb, kernel[:b]+'#ifdef HALVES\n'+extra+source+'#else\n'+kernel[b:e]+'#endif\n'+kernel[e:]
