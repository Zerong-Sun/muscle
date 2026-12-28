"""Conservative far-round masks for the pinned OpenMM GPU benchmark."""


def adapt(nb, kernel, force, replace):
    a = kernel.index('__kernel void findBlocksWithInteractions')
    b = kernel.index('#else\n// This is the old implementation',a)
    body = kernel[a:b]
    # Each compacted 32-column tile owns a 32-bit OR of possibly-near rotations.
    # One extra local word for the partial tile is not necessary: the input
    # buffer never exceeds 256 columns including the last incoming warp.
    body = replace(body,'int neighborsInBuffer = 0;', '''int neighborsInBuffer = 0;
        __local volatile uint* uncertain = roundWords + (warpStart/32)*(BUFFER_SIZE/32);
        if (indexInWarp < BUFFER_SIZE/32) uncertain[indexInWarp] = 0;
        SYNC_WARPS;''')
    body = replace(body,'__local int workgroupBuffer[BUFFER_SIZE*(GROUP_SIZE/32)];',
                   '''__local int workgroupBuffer[BUFFER_SIZE*(GROUP_SIZE/32)];
    __local volatile uint roundWords[(BUFFER_SIZE/32)*(GROUP_SIZE/32)];''')
    body = replace(body,'bool interacts = false;', 'bool interacts = false; uint nearRows = 0;')
    body = replace(body,'interacts |= dot(delta,delta) <= limit*limit;', '''real d2 = dot(delta,delta);
                                interacts |= d2 <= limit*limit;
                                real inner = 0.50002f+pos2.w+posBuffer[warpStart+j].w;
                                nearRows |= ((uint)(d2 <= inner*inner)) << ((32-j)&31);''',2)
    body = replace(body,'''if (interacts)
                        buffer[neighborsInBuffer+atomCountBuffer[get_local_id(0)].y-1] = atom2;''',
                   '''if (interacts) {
                        uint slot = neighborsInBuffer+atomCountBuffer[get_local_id(0)].y-1;
                        buffer[slot] = atom2;
                        // rotation=(compacted column-row) mod 32
                        if (nearRows) atomic_or(uncertain+(slot>>5), rotate(nearRows,slot&31u));
                    }''')
    body = replace(body,'interactingTiles[newTileStartIndex+indexInWarp] = x;',
                   '''vstore2((int2)(x,as_int(~uncertain[indexInWarp])),
                                newTileStartIndex+indexInWarp, interactingTiles);''',2)
    body = replace(body,'neighborsInBuffer -= TILE_SIZE*tilesToStore;', '''// Retain the unflushed partial tile at slot zero.
                        SYNC_WARPS;
                        uint carry = tilesToStore < BUFFER_SIZE/32 ? uncertain[tilesToStore] : 0u;
                        SYNC_WARPS;
                        if (indexInWarp < BUFFER_SIZE/32)
                            uncertain[indexInWarp] = indexInWarp == 0 ? carry : 0u;
                        SYNC_WARPS;
                        neighborsInBuffer -= TILE_SIZE*tilesToStore;''')
    kernel = kernel[:a]+body+kernel[b:]
    init = 'interactingTiles.initialize<cl_int>(context, maxTiles, "interactingTiles");'
    nb = replace(nb,init,'''if (getenv("ROUND_MASK"))
            interactingTiles.initialize<cl_int2>(context, maxTiles, "interactingTiles");
        else '''+init)
    key = 'if (getenv("NARROW")) file='
    nb = replace(nb,key,'''if (getenv("ROUND_MASK")) {
            if (!getenv("NARROW") || !getenv("LOCAL_RANK") || !getenv("MOTION") ||
                getenv("HALVES") || getenv("TIER") || getenv("PACK") || getenv("UNROLL") ||
                !getenv("EW") || string(getenv("EW"))!="far8wide")
                throw OpenMMException("Round masks require the narrow motion-rank far8wide configuration");
            file=R"mmcode('''+kernel+''')mmcode";
        }
        '''+key)
    head, ordinary = force.split('    // Second loop:')
    ordinary = replace(ordinary,'x = tiles[pos];','''int2 info = vload2(pos,tiles);
        x = info.x;
        uint farRounds = as_uint(info.y);''')
    ordinary = replace(ordinary,'                        COMPUTE_INTERACTION', '''#ifdef USE_ROUND_MASK
                        if (farRounds & (1u<<j)) {
                            ROUND_FAR_CODE
                        } else {
                            ROUND_OTHER_CODE
                        }
#else
                        COMPUTE_INTERACTION
#endif''',2)
    key = 'if (getenv("NARROW")) impl='
    return replace(nb,key,'''if (getenv("ROUND_MASK")) {
        impl=R"mmcode('''+head+'    // Second loop:'+ordinary+''')mmcode";
        string mode(getenv("ROUND_MASK"));
        string test("if (r>=0.5f)");
        if (source.find(test)==string::npos)
            throw OpenMMException("Round mask requires the far8wide pair expression");
        if (mode!="mark") defines["USE_ROUND_MASK"]="1";
        replacements["ROUND_FAR_CODE"]=context.replaceStrings(source,{{test,"if (true)"}});
        replacements["ROUND_OTHER_CODE"]=(mode=="group" ?
            context.replaceStrings(source,{{test,"if (false)"}}) : source);
    }
    '''+key)
