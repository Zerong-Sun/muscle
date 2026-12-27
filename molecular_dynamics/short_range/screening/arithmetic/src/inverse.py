"""Replay the active r² stream on one worker, separately from the 4-thread attribution."""
from pathlib import Path
h=Path('stage.h').read_text()
a=h.index('        if constexpr(S==17) {')
b=h.index('        const auto inverseR = rsqrt(r2);',a)
h=h[:a]+'''        distances.push_back(r2);
        continue;
'''+h[b:]
Path('inverse.h').write_text(h)
code=Path('stages.cpp').read_text().replace('#include "stage.h"', '''static vector<fvec4> distances;
#include "inverse.h"
template<int count> __attribute__((noinline)) void replay(){
    for(auto d:distances){
        if constexpr(count==0)hold(d);
        else {
            float32x4_t a=d;
            auto y=vrsqrteq_f32(a);
            for(int i=1;i<count;i++)y=vmulq_f32(y,vrsqrtsq_f32(vmulq_f32(a,y),y));
            hold(fvec4(y));
            if constexpr(count==3)hold(fvec4(vmulq_f32(a,y)));
        }
    }
}''')
code=code[:code.index('    #define MAKE')]+'''    distances.reserve(652599);
    add(new StageKernel<fvec4,17>(list));
    for(auto& f:force) fill_n(&f[0],4*n,0.0f);
    kernels[0]->calculateDirectIxn(n,&posq[0],pos,params,c6,excl,force,nullptr,serial);
    if(distances.size()!=652599)return 3;
    void (*fn[])()={replay<0>,replay<1>,replay<2>,replay<3>};
    const char* labels[]={"read","estimate","newton1","invR_r"};
    vector<int> ids={0,1,2,3};
    mt19937 rng(20261227);
    ofstream out("archive/inverse_times.csv");
    out<<"round,variant,ms\\n"<<setprecision(10);
    for(int r=-1;r<31;r++){
        shuffle(ids.begin(),ids.end(),rng);
        for(int id:ids){
            fn[id]();
            auto start=chrono::steady_clock::now();
            for(int k=0;k<12;k++)fn[id]();
            double ms=chrono::duration<double,milli>(chrono::steady_clock::now()-start).count()/12;
            if(r>=0)out<<r<<","<<labels[id]<<","<<ms<<"\\n";
        }
    }
}
'''
Path('inverse.cpp').write_text(code)
