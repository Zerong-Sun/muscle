"""Use exactly the compiled vector functions for both the protein snapshot and a uniform grid."""
from pathlib import Path
from fit import variants
names=['combo',*variants]
# Run inside StageKernel so the baseline uses OpenMM's actual tables, including its rounding.
h=Path('stage.h').read_text()
combo=Path('combo.h').read_text()
a='    // Compute the set of 8 index positions'
b='    const auto coeff2'
h=h[:h.index(a)]+combo[combo.index(a):combo.index(b)]+h[h.index(b):]
a=h.index('        if constexpr(S==17) {')
b=h.index('        FVEC energy, dEdR;',a)
h=h[:a]+'''        const auto inverseR = rsqrt(r2);
        const auto r = r2*inverseR;
        const auto q=blockAtomCharge*posq[4*atom+3];
        auto test=[&](fvec4 r,fvec4 r2,fvec4 inv,int count,int mode){
            const fvec4 tab=approximateFunctionFromTable(ewaldScaleTable,r,FVEC(ewaldDXInv));
            const fvec4 pot=approximateFunctionFromTable(erfcTable,alphaEwald*r,FVEC(erfcDXInv));
            double refS[4],refU[4],dist[4];
            for(int j=0;j<4;j++){
                dist[j]=std::sqrt(double(r2[j]));
                const double z=double(alphaEwald)*dist[j];
                refU[j]=std::erfc(z);
                refS[j]=refU[j]+(2/std::sqrt(std::acos(-1.0)))*z*std::exp(-z*z);
            }
            auto obs=[&](int id,fvec4 fs,fvec4 fu){
                auto radial=(q*inv*fs)*(inv*inv);
                auto potential=q*inv*fu;
                for(int j=0;j<count;j++){
                    if(!mode&&!include[j])continue;
                    auto& m=errors[id][mode];
                    m[0].add(fs[j]-refS[j]);m[1].add(fu[j]-refU[j]);
                    if(!mode){
                        m[2].add(double(radial[j])*dist[j]-q[j]*refS[j]/r2[j]);
                        m[3].add(double(potential[j])-q[j]*refU[j]/dist[j]);
                    }
                    if(dist[j]>.99){
                        m[4].add(fs[j]-refS[j]);m[5].add(fu[j]-refU[j]);
                    }
                }
            };
            obs(0,tab,pot);
''' + ''.join(f'            obs({i},scale_{v}(r,r2),potential_{v}(r,r2));\\n' if v!='tabledual' else f'            obs({i},tab,pot);\\n' for i,v in enumerate(names[1:],1)).replace('\\n','\n')+'''
        };
        if(!tested){
            tested=true;
            constexpr int n=1048576;
            for(int i=0;i<=n;i+=4) {
                fvec4 rr(float(i)/n,float(i+1)/n,float(i+2)/n,float(i+3)/n);
                fvec4 d=rr*rr;
                auto inv=rsqrt(d);
                test(blendZero(d*inv,d>fvec4(0.f)),d,inv,min(4,n-i+1),1);
            }
        }
        test(r,r2,inverseR,4,0);
        continue;
''' +h[b:]
Path('accuracy.h').write_text(h)
prologue='''struct Acc {
    long long n=0;double sum=0,sq=0,peak=0;
    void add(double x){ if(!isfinite(x))abort(); n++;sum+=x;sq+=x*x;peak=max(peak,abs(x)); }
};
static bool tested=false;
static Acc errors[32][2][6];
'''+''.join(f'#include "{v}_math.h"\n' for v in variants)+'#include "accuracy.h"'
s=Path('stages.cpp').read_text().replace('#include "stage.h"',prologue)
s=s[:s.index('    #define MAKE')]+'''    add(new StageKernel<fvec4,17>(list));
    for(auto& f:force) fill_n(&f[0],4*n,0.0f);
    kernels[0]->calculateDirectIxn(n,&posq[0],pos,params,c6,excl,force,nullptr,serial);
    ofstream out("archive/accuracy.csv");
    out<<"variant,sample,quantity,n,bias,rms,peak\\n"<<setprecision(13);
    vector<string> label={'''+','.join('"'+v+'"' for v in names)+'''};
    const char* name[]={"S","U","radial","energy","S_tail","U_tail"};
    for(int i=0;i<label.size();i++)for(int k=0;k<2;k++)for(int j=0;j<6;j++){
        auto a=errors[i][k][j];
        if(a.n)out<<label[i]<<","<<(k?"grid":"snapshot")<<","<<name[j]<<","<<a.n<<","<<a.sum/a.n<<","<<sqrt(a.sq/a.n)<<","<<a.peak<<"\\n";
    }
}
'''
Path('accuracy.cpp').write_text(s)
