"""One thread: stream (r, r²) in hit order. Time only S(r), excluding setup and selection."""
from pathlib import Path
from fit import variants
h=Path('stage.h').read_text()
combo=Path('combo.h').read_text()
a='    // Compute the set of 8 index positions'
b='    const auto coeff2'
h=h[:h.index(a)]+combo[combo.index(a):combo.index(b)]+h[h.index(b):]
a=h.index('        if constexpr(S==17) {')
b=h.index('        FVEC energy, dEdR;',a)
h=h[:a]+'''        const auto inverseR=rsqrt(r2);
        const auto r=r2*inverseR;
        stream.push_back({r,r2});
        continue;
'''+h[b:]
labels=['combo',*variants]
defs='public:\n'
for v in labels:
    y=('approximateFunctionFromTable(ewaldScaleTable,p.r,FVEC(ewaldDXInv))'
       if v in ('combo','tabledual') else f'scale_{v}(p.r,p.d)')
    defs+='    __attribute__((noinline)) void run_'+v+'() { for(const Pair& p:stream) { const fvec4 val='+y+'; hold(val); } }\n'
defs+='    void call(int i) {switch(i){'+''.join(f'case {i}:run_{v}(); break;' for i,v in enumerate(labels))+'}}\n'
h=h.replace('    StageKernel(const CpuNeighborList& neighbors);','    StageKernel(const CpuNeighborList& neighbors);\n'+defs)
Path('replay.h').write_text(h)
prologue='''struct Pair {fvec4 r,d;};
static vector<Pair> stream;
'''+''.join(f'#include "{v}_math.h"\n' for v in variants)+'#include "replay.h"'
s=Path('stages.cpp').read_text().replace('#include "stage.h"',prologue)
s=s[:s.index('    #define MAKE')]+'''    auto k=new StageKernel<fvec4,17>(list);
    add(k);
    stream.reserve(652599);
    for(auto& f:force)fill_n(&f[0],4*n,0.f);
    k->calculateDirectIxn(n,&posq[0],pos,params,c6,excl,force,nullptr,serial);
    if(stream.size()!=652599)return 2;
    ofstream out("archive/replay_times.csv");
    out<<"round,variant,ms\\n"<<setprecision(10);
    vector<string> labels={'''+','.join('"'+v+'"' for v in labels)+'''};
    vector<int> ids(labels.size());
    iota(ids.begin(),ids.end(),0);
    mt19937 rng(20261227);
    for(int r=-1;r<(getenv("CHECK_ONLY") ? 0:31);r++){
        shuffle(ids.begin(),ids.end(),rng);
        for(int i:ids){
            k->call(i);
            auto t=chrono::steady_clock::now();
            for(int j=0;j<8;j++)k->call(i);
            double ms=chrono::duration<double,milli>(chrono::steady_clock::now()-t).count()/8;
            if(r>=0)out<<r<<","<<labels[i]<<","<<ms<<endl;
        }
    }
}
'''
Path('replay.cpp').write_text(s)
