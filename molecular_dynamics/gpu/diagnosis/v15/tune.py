"""Second screen. Remove a redundant tiny-value branch and vary GPU work layout."""
from share import once, between, Path

src=Path('gen/SharedMesh.cpp').read_text()
v=between(src,'R"v14(',')v14"')
baseline=between(Path('gen/FastMesh.cpp').read_text(),'R"v14(',')v14"')
original=between(baseline,'KERNEL void gridInterpolateForce','KERNEL void gridInterpolateChargeDerivatives')
original=once(original,'        ) {','        , GLOBAL const real4* RESTRICT cache) {')
gather=between(v,'KERNEL void gridInterpolateForce','KERNEL void gridInterpolateChargeDerivatives')
t=once(v,gather,'#if V15 == 0\n'+original+'#else\n'+gather+'#endif\n')
t=once(t,'#elif V15 == 1','#elif V15 == 0\n        // no write and no read\n#elif V15 == 1')
t=once(t,'if (fabs(add) > 2.3e-10f) {','{')
t=once(t,'''    for (int i=GLOBAL_ID; i<NUM_ATOMS*5; i+=GLOBAL_SIZE) {
        const int slot=i/5, lane=i%5;''','''    for (int i=GLOBAL_ID; i<NUM_ATOMS*V15_THREADS; i+=GLOBAL_SIZE) {
#ifdef V15_TRANSPOSE
        const int slot=i%NUM_ATOMS, lane=i/NUM_ATOMS;
#else
        const int slot=i/V15_THREADS, lane=i%V15_THREADS;
#endif''')
t=once(t,'int iz=lane;', 'int iz=lane%5;')
key='for (int iy = 0; iy < PME_ORDER; iy++) {'
t=t.replace(key,'''#if V15_THREADS == 25
            {
                int iy=lane/5;
#else
            '''+key+'''
#endif''',1)
src=once(src,v,t)
src=once(src,'mode<1 || mode>6','mode<7 || mode>15')
src=once(src,'pmeDefines["V15"]=cc.intToString(mode);','''const int cacheMode=(mode==7 || mode==15) ? 0 : (mode==11 || mode==13) ? 5 : 2;
            pmeDefines["V15"]=cc.intToString(cacheMode);
            pmeDefines["V15_THREADS"]=(mode==11 || mode==12) ? "25" : "5";
            pmeDefines["V15_BLOCK"]=mode==10 ? "256" : (mode==9 || mode==11 || mode==12 || mode==15) ? "128" : "64";
            if (mode==14) pmeDefines["V15_TRANSPOSE"]="1";''')
src=once(src,'mode==1 ? 1 : mode==2 ? 4 : mode==4 ? 10 : 8','cacheMode==0 ? 1 : cacheMode==2 ? 4 : 8')
src=once(src,'pmeSpreadChargeKernel->execute(cc.getNumAtoms());','''int block=atoi(pmeDefines.at("V15_BLOCK").c_str());
            pmeSpreadChargeKernel->execute(block==64 ? cc.getNumAtoms() : cc.getNumAtoms()*5,block);''')
Path('gen/TunedMesh.cpp').write_text(src)
