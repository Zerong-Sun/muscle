"""Third screen. Compare matched controls and local 32-atom spline tiles."""
from share import once, between, Path, geom, lower, last, pack
src=Path('gen/SharedMesh.cpp').read_text()
v=between(src,'R"v14(',')v14"')
base=between(Path('gen/FastMesh.cpp').read_text(),'R"v14(',')v14"')
def spread(cl):
    return between(cl,'KERNEL void gridSpreadCharge','KERNEL void finishSpreadCharge')
def gather(cl):
    return between(cl,'KERNEL void gridInterpolateForce','KERNEL void gridInterpolateChargeDerivatives')
a=spread(v)
b=gather(v)
# For each 160-thread group, 32 producers write a local tile, then five
# neighboring threads per atom consume it. No early return around a barrier.
head=between(a,'#if V15 == 6','        int zindex =')
tile='''    __local real4 tile[5*32];
    for (int start=32*GROUP_ID;start<NUM_ATOMS;start+=32*NUM_GROUPS) {
        if (LOCAL_ID<32 && start+LOCAL_ID<NUM_ATOMS) {
            int slot=start+LOCAL_ID;
            int atom=pmeAtomGridIndex[slot].x;
            real4 pos=posq[atom];
            const real charge=(CHARGE)*EPSILON_FACTOR;
'''+geom+lower+pack+'''#if V15 == 2
            cache[slot]=(real4)(data[0],cell);
            cache[slot+NUM_ATOMS]=(real4)(data[1],dr.x);
            cache[slot+2*NUM_ATOMS]=(real4)(data[2],dr.y);
            cache[slot+3*NUM_ATOMS]=(real4)(data[3],dr.z);
#endif
'''+last+'''            for (int k=0;k<5;++k)
                tile[5*LOCAL_ID+k]=(real4)(data[k].x,data[k].y,data[k].z*charge,cell);
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        if (start+LOCAL_ID/5<NUM_ATOMS) {
            int iz=LOCAL_ID%5;
            int offset=LOCAL_ID-iz;
            real4 tz=tile[LOCAL_ID];
            int key=(int)tz.w;
            int3 gridIndex=make_int3(key>>12,(key>>6)&63,key&63);
            for (int k=0;k<5;++k) data[k]=tile[offset+k].xyz;
'''
local=once(a,head,tile)
local=once(local,between(local,'        real dz =','        for (int ix'), '        real dz=tz.z;\n')
local=once(local,'#if V15 == 6\n        }\n#endif','        }\n        barrier(CLK_LOCAL_MEM_FENCE);')
def stub(kernel):
    return once(kernel,'        ) {','        , GLOBAL real4* RESTRICT cache) {')
t=once(v,a,'#ifdef V15_TILE\n'+local+'#elif V15 == 0\n'+stub(spread(base))+'#else\n'+a+'#endif\n')
# Close the conditional before the finishSpreadCharge preprocessor block.
suffix='#ifdef USE_FIXED_POINT_CHARGE_SPREADING\n\n'
for marker in ['#elif V15 == 0','#else\nKERNEL void gridSpreadCharge','#endif\nKERNEL void finishSpreadCharge']:
    t=once(t,suffix+marker,(marker if 'finishSpread' not in marker else '#endif\n'+suffix+'KERNEL void finishSpreadCharge'))
t=once(t,b,'#if V15 == 0\n'+stub(gather(base))+'#else\n'+b+'#endif\n')
src=once(src,v,t)
src=once(src,'mode<1 || mode>6','mode<16 || mode>22')
src=once(src,'pmeDefines["V15"]=cc.intToString(mode);','''const int cacheMode=(mode==16 || mode==19 || mode==21) ? 0 : mode==17 ? 1 : 2;
            pmeDefines["V15"]=cc.intToString(cacheMode);
            pmeDefines["V15_BLOCK"]=mode>=21 ? "160" : mode>=19 ? "256" : "128";
            if (mode>=21) pmeDefines["V15_TILE"]="1";''')
src=once(src,'mode==1 ? 1 : mode==2 ? 4 : mode==4 ? 10 : 8','cacheMode==2 ? 4 : 1')
src=once(src,'pmeSpreadChargeKernel->execute(cc.getNumAtoms());','''pmeSpreadChargeKernel->execute(cc.getNumAtoms()*5,atoi(pmeDefines.at("V15_BLOCK").c_str()));''')
Path('gen/GroupMesh.cpp').write_text(src)
