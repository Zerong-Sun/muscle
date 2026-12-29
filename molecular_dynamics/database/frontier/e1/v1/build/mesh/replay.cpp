// Offline SI4 assignment uses the window from Acellera (see upstream/LICENSE).
// All lengths here are nm and all energies kJ/mol.
#include "upstream/bcc_ortho.cpp"
#include <cstdint>
#include <cassert>
#include "rect.inc"
#include <utility>

using namespace acemd;
constexpr double K = 138.93545764438198;
constexpr double alpha = 3.12341327434;

extern "C" void design(const double *box, const int *n, double rc, double water,
                       int order, double *coeff, double *green) {
    const std::array<double,3> L{box[0],box[1],box[2]};
    auto e = rectangular(L,n,rc,water,order);
    if(n[0]==n[1] && n[1]==n[2]) {
        set_log_callback([](const char*){});
        auto base=make_bcc_ortho(L,rc,water,order,0.,.09572,.15139006545273224,0.,n[0]);
        assert(e.A==base.A && e.bccInfluence==base.bccInfluence && e.bccMinus==base.bccMinus);
        assert(std::abs(e.meshSelfOffset-base.meshSelfOffset)<1e-10);
        e=std::move(base);
    }
    std::copy(e.A.begin(),e.A.end(),coeff);
    std::copy(e.bccSI.begin(),e.bccSI.end(),coeff+8);
    coeff[13]=e.meshSelfOffset-.5*e.farAtZero;
    coeff[14]=e.bccPairForceRms;
    std::copy(e.bccInfluence.begin(),e.bccInfluence.end(),green);
    std::copy(e.bccMinus.begin(),e.bccMinus.end(),green+e.bccInfluence.size());
}

struct Axis {
    int id[4];
    double w[4], d[4];
    void set(double pos,int n,const double *c,double scale) {
        const int base=int(std::floor(pos));
        for(int j=0;j<4;j++) id[j]=((base+j-1)%n+n)%n;
        const double t=pos-base,x=2*t-1,r=x*x,z=(1-r)*(1-r),dr=4*x,dz=-2*(1-r)*dr;
        const double s=.5*(c[0]-t*(1-t))+z*(c[1]+r*c[3]);
        const double ds=.5*x+dz*(c[1]+r*c[3])+z*dr*c[3];
        const double a=.125-.75*c[0]+(.25*c[0]-.125)*r+z*(c[2]+r*c[4]);
        const double da=(.25*c[0]-.125)*dr+dz*(c[2]+r*c[4])+z*dr*c[4];
        w[0]=.5*(s+x*a); w[3]=.5*(s-x*a);
        w[1]=1-t-2*w[0]+w[3]; w[2]=t+w[0]-2*w[3];
        d[0]=.5*(ds+2*a+x*da); d[3]=.5*(ds-2*a-x*da);
        d[1]=-1-2*d[0]+d[3]; d[2]=1+d[0]-2*d[3];
        for(double& v:d) v*=scale;
    }
};

extern "C" void assign(int gather,int count,const double *x,const double *q,const double *box,
                       const int *n,const double *c,double *mesh,double *force) {
    for(int b=0;b<2;b++) {
        double *v=mesh+b*n[0]*n[1]*n[2];
        for(int i=0;i<count;i++) {
            Axis a[3];
            for(int k=0;k<3;k++) a[k].set(x[3*i+k]*n[k]/box[k]-.5*b,n[k],c+8,n[k]/box[k]);
            double f[3]={};
            for(int u=0;u<4;u++) for(int j=0;j<4;j++) {
                auto row=v+(a[0].id[u]*n[1]+a[1].id[j])*n[2];
                double w=a[0].w[u]*a[1].w[j];
                if(!gather) {
                    for(int k=0;k<4;k++) row[a[2].id[k]]+=q[i]*w*a[2].w[k];
                } else {
                    double p=0,d=0;
                    for(int k=0;k<4;k++) {
                        const double value=row[a[2].id[k]];
                        p+=value*a[2].w[k]; d+=value*a[2].d[k];
                    }
                    f[0]+=a[0].d[u]*a[1].w[j]*p; f[1]+=a[0].w[u]*a[1].d[j]*p; f[2]+=w*d;
                }
            }
            if(gather) for(int k=0;k<3;k++) force[3*i+k]-=q[i]*f[k];
        }
    }
}

// Subtract the old Ewald near kernel once. Exceptions enter the same difference
// because the bare 1/r term cancels between the two exclusion corrections.
extern "C" double near(int count,const double *x,const double *q,const double *box,
        const int *lj,const int *excluded,int m,int nc,const double *rc,
        const double *power,double *force,double *energy,double *pairs) {
    double old=0;
    int e=0;
    for(int i=0;i<count;i++) for(int j=i+1;j<count;j++) {
        bool ex=e<m && excluded[2*e]==i && excluded[2*e+1]==j;
        e+=ex;
        double d[3],r2=0;
        for(int k=0;k<3;k++) {
            double v=x[3*i+k]-x[3*j+k];
            v-=box[k]*std::nearbyint(v/box[k]); d[k]=v; r2+=v*v;
        }
        if(r2>=1.) {assert(!ex); continue;}
        const double r=std::sqrt(r2), ir=1/r, charge=K*q[i]*q[j];
        const double gauss=std::exp(-alpha*alpha*r2)*2*alpha/std::sqrt(M_PI);
        const double er=std::erfc(alpha*r)*ir;
        old+=charge*er;
        const double old_f=charge*(gauss+er)/r2;
        for(int k=0;k<3;k++) {
            force[3*i+k]+=old_f*d[k]; force[3*j+k]-=old_f*d[k];
        }
        for(int b=0;b<nc;b++) {
            const bool inside=r<rc[b];
            if(!ex) {
                bool a=inside && charge!=0, l=lj[i] && lj[j];
                pairs[3*b]+=a; pairs[3*b+1]+=l; pairs[3*b+2]+=a||l;
            }
            if(!inside) continue;
            const double ri=1/rc[b], t=r2*ri*ri;
            const double *p=power+8*b;
            double val=p[7],der=0;
            for(int k=6;k>=0;k--) {der=der*t+val; val=val*t+p[k];}
            energy[b]+=charge*(ir-2*ri*val);
            double f=charge*(ir/r2+4*ri*ri*ri*der);
            double *out=force+3*count*(b+1);
            for(int k=0;k<3;k++) {out[3*i+k]+=f*d[k];out[3*j+k]-=f*d[k];}
        }
    }
    assert(e==m);
    for(int b=0;b<nc;b++) {
        energy[b]-=old;
        for(int k=0;k<3*count;k++) force[(b+1)*3*count+k]-=force[k];
    }
    return old;
}
