"""Second stage: exact signed two-plane fixed point with 32-bit conversions."""
from pathlib import Path
from mesh import once

p=Path('gen/CommonCalcNonbondedForce.cpp')
s=p.read_text()
s=once(s,'if (!(bound<100000))','if (!(bound<60000))')
s=once(s,'if (getenv("V14_SPLIT"))', '''if (getenv("V14_FAST")) pmeDefines["FAST_GRID"]="1";
                if (getenv("V14_SPARSE")) pmeDefines["SPARSE_GRID"]="1";
                if (getenv("V14_SPLIT"))''')
s=once(s,'<<pmeDefines.count("ONE_SITE")<<endl;', '''<<pmeDefines.count("ONE_SITE")<<" "
                    <<pmeDefines.count("FAST_GRID")<<pmeDefines.count("SPARSE_GRID")<<" "
                    <<(getenv("V14_PERIOD") ? atoi(getenv("V14_PERIOD")) : 4)<<endl;''')
s=once(s,'stepsToSort = (cc.getNumAtoms() > 15000) ? 1 : 3;',
       'stepsToSort = getenv("V14_PERIOD") ? atoi(getenv("V14_PERIOD"))-1 : 3;')
s=once(s,'#ifdef SPLIT_GRID\n                    mm_long v', '''#ifdef FAST_GRID
                    GLOBAL uint* words = (GLOBAL uint*) pmeGrid;
                    real x = add*32768.0f;
                    int high = convert_int_rtz(x);
                    int low = convert_int_rtz((x-(real)high)*131072.0f);
                    atomic_add(words+index, (uint)low);
#ifdef SPARSE_GRID
                    if (high != 0)
#endif
                        atomic_add(words+index+GRID_SIZE_X*GRID_SIZE_Y*GRID_SIZE_Z, (uint)high);
#elif defined(SPLIT_GRID)
                    mm_long v''')
s=once(s,'#ifdef SPLIT_GRID\n        GLOBAL const uint* words', '''#ifdef FAST_GRID
        GLOBAL const uint* words = (GLOBAL const uint*)grid1;
        mm_long v = (mm_long)as_int(words[index+gridSize])*131072L+(mm_long)as_int(words[index]);
        grid2[index] = scale*v;
#elif defined(SPLIT_GRID)
        GLOBAL const uint* words''')
Path('gen/FastMesh.cpp').write_text(s)
