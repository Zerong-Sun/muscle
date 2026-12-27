"""Use a separate, untimed, serial kernel on the same snapshot for lane diagnostics."""
from pathlib import Path
s=Path('stage.h').read_text()
start=s.index('        if constexpr(S==17) {')
end=s.index('        const auto inverseR = rsqrt(r2);',start)
s=s[:start]+s[end:]
s=s.replace('        FVEC energy, dEdR;', '''        auto& runs=switches[blockIndex];
        const int current=atomParameters[atom].second!=0;
        runs.changed+=(runs.last>=0 && current!=runs.last);
        runs.last=current;
        runs.count++;
        runs.yes+=current;
        const fvec4 y0=vrsqrteq_f32(r2);
        const fvec4 y1=vmulq_f32(y0,vrsqrtsq_f32(vmulq_f32(y0,r2),y0));
        const FVEC f2=approximateFunctionFromTable(ewaldScaleTable,r,FVEC(ewaldDXInv));
        const FVEC f1=approximateFunctionFromTable(ewaldScaleTable,y1*r2,FVEC(ewaldDXInv));
        const ivec4 code=min(floor(r*ewaldDXInv),float(NUM_TABLE_POINTS));
        const auto sig=blockAtomSigma+atomParameters[atom].first;
        const auto eps=blockAtomEpsilon*atomParameters[atom].second;
        for(int l=0;l<4;l++){
            hist[code[l]][0]++;
            if(!include[l]) continue;
            hist[code[l]][1]++;
            const double rr=std::sqrt(double(r2[l])),z=rr*double(alphaEwald);
            const double factor=std::erfc(z)+2/std::sqrt(std::acos(-1.0))*z*std::exp(-z*z);
            const double t=std::pow(double(sig[l])/rr,6);
            const double lj=double(eps[l])*t*(12*t-6);
            const auto ljTest=[&](float ir){
                const float b=ir*sig[l];
                const float a=b*b;
                const float a6=a*a*a;
                const float p=eps[l]*a6;
                return double(p*(12.0f*a6-6.0f));
            };
            const double values[]={double(y0[l])*rr-1,double(y1[l])*rr-1,double(inverseR[l])*rr-1,
                             f1[l]-factor,f2[l]-factor,ljTest(y1[l])-lj,ljTest(inverseR[l])-lj};
            for(int m=0;m<(eps[l]!=0?7:5);m++) moments[m].add(values[m]);
        }
        FVEC energy, dEdR;''')
Path('lane.h').write_text(s)
cpp=Path('stages.cpp').read_text().replace('#include "stage.h"', '''struct Switches { int last=-1,changed=0,count=0,yes=0; };
static vector<Switches> switches;
struct Stat {
    long long n=0;
    double ab=0,ss=0,peak=0;
    void add(double v){n++;ab+=fabs(v);ss+=v*v;peak=max(peak,fabs(v));}
} moments[7];
static long long hist[2049][2];
#include "lane.h"''')
cpp=cpp[:cpp.index('    #define MAKE(I)')]+'''    switches.resize(list.getNumBlocks());
    add(new StageKernel<fvec4,17>(list));
    for(auto& f:force)fill_n(&f[0],4*n,0.0f);
    kernels[0]->calculateDirectIxn(n,&posq[0],pos,params,c6,excl,force,nullptr,serial);
    ofstream transitions("archive/lj_transitions.csv");
    transitions<<"block,groups,lj_groups,changes\\n";
    for(int i=0;i<switches.size();i++){
        auto c=switches[i];
        transitions<<i<<","<<c.count<<","<<c.yes<<","<<c.changed<<"\\n";
    }
    ofstream out("archive/lane_errors.csv");
    out<<"quantity,n,mean_abs,rms,peak\\n"<<setprecision(12);
    const char* label[]={"invr_est_rel","invr_1_rel","invr_2_rel","scale_1_abs","scale_2_abs","lj_1_abs","lj_2_abs"};
    for(int i=0;i<7;i++){
        auto v=moments[i];
        out<<label[i]<<","<<v.n<<","<<v.ab/v.n<<","<<sqrt(v.ss/v.n)<<","<<v.peak<<"\\n";
    }
    ofstream lut("archive/lookup.csv");
    lut<<"index,issued,valid\\n";
    for(int i=0;i<=2048;i++)lut<<i<<","<<hist[i][0]<<","<<hist[i][1]<<"\\n";
}
'''
Path('lane.cpp').write_text(cpp)
