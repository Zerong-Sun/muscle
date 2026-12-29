// Derived from Acellera Therapeutics' orthorhombic BCC designer, MIT,
// see upstream/LICENSE. Extend to different even sample counts on each axis.
// Avoid rounding up all three dimensions to meet the longest axis's spacing.
// This file is included in the same translation unit as upstream/bcc_ortho.cpp.
namespace acemd {
EspSplit rectangular(const std::array<double,3>& box, const int *n, double rc,
                     double water, int order) {
    const Quad quad;
    const int hx=n[0]/2, hy=n[1]/2, hz=n[2]/2;
    constexpr float shape[]={.36671100225322f,-.0092870629087298f,.0047363463727301f,
                             .0040502984581905f,.0011180515832606f};
    const auto wx=window_intensity(quad,shape,n[0]);
    const auto wy=window_intensity(quad,shape,n[1]);
    const auto wz=window_intensity(quad,shape,n[2]);
    const double gf=4*pi/(box[0]*box[1]*box[2]);
    const double step[]={2*pi/box[0],2*pi/box[1],2*pi/box[2]};
    auto idx=[=](int i,int j,int k){return (i*(hy+1)+j)*(hz+1)+k;};
    std::vector<Mode> modes((hx+1)*(hy+1)*(hz+1));
    Mat obj{};
    for(int x=0;x<=hx;x++) for(int y=0;y<=hy;y++) for(int z=0;z<=hz;z++) {
        Mode& m=modes[idx(x,y,z)];
        int mult=(x&&x<hx?2:1)*(y&&y<hy?2:1)*(z&&z<hz?2:1);
        double src[2]={}, dst[2]={};
        for(int i=-M;i<=M;i++) for(int j=-M;j<=M;j++) for(int k=-M;k<=M;k++) {
            int u=x+i*n[0],v=y+j*n[1],w=z+k*n[2];
            double a=u*step[0], b=v*step[1], c=w*step[2], k2=a*a+b*b+c*c;
            if(k2==0) continue;
            double kr=std::sqrt(k2);
            double source=(1-water)+water*(1-(4./3)*sinc(kr*.09572)+(1./3)*sinc(kr*.15139006545273224));
            double p=wx[std::abs(u)]*wy[std::abs(v)]*wz[std::abs(w)];
            int branch=(i+j+k)&1;
            auto J=hankel(kr*rc);
            for(double& value:J) value*=gf/k2;
            outer(obj,J,mult*source*k2);
            src[branch]+=p*source;
            dst[branch]+=p*k2;
            for(int d=0;d<B;d++) m.c[branch][d]+=p*source*k2*J[d];
        }
        for(int b=0;b<2;b++) if((x||y||z) && src[b]*dst[b]>1e-24) {
            m.norm[b]=1/(src[b]*dst[b]);
            outer(obj,m.c[b],-mult*m.norm[b]);
        }
    }
    const auto leg=solve(obj,order);
    EspSplit e;
    e.rc=rc; e.P=4; e.bcc=true; e.bccBox=box;
    e.bccSI.assign(shape,shape+5);
    e.A.resize(B);
    for(int i=0;i<B;i++) {
        const double angle=pi*(i+.5)/B, t=std::sqrt((1+std::cos(angle))*.5);
        std::array<double,2*B> P{1,t};
        for(int j=1;j<2*B-1;j++) P[j+1]=((2*j+1)*t*P[j]-j*P[j-1])/(j+1);
        double value=leg[0];
        for(int j=1;j<B;j++) value+=leg[j]*(P[2*j+1]-P[2*j-1])/(t*(4*j+1));
        for(int j=0;j<B;j++) e.A[j]+=value*std::cos(j*angle)*(j?1.:.5)/B;
    }
    prepare_bcc_split(e,B-1);
    // Integrate the diagonal of the discrete Green function over grid phase.
    auto sums=[](const std::vector<double>& weights,int count) {
        std::vector<std::array<double,2>> result(count);
        for(int i=0;i<count;i++) for(int j=-8;j<=8;j++) {
            int k=(i<=count/2?i:i-count)+j*count;
            result[i][j&1]+=weights[std::abs(k)];
        }
        return result;
    };
    auto sx=sums(wx,n[0]),sy=sums(wy,n[1]),sz=sums(wz,n[2]);
    double diagonal=0;
    for(int i=0;i<n[0];i++) for(int j=0;j<n[1];j++) for(int k=0;k<=hz;k++) {
        auto& m=modes[idx(std::min(i,n[0]-i),std::min(j,n[1]-j),k)];
        double a=float(dot(m.c[0],leg)*m.norm[0]), b=float(dot(m.c[1],leg)*m.norm[1]);
        e.bccInfluence.push_back(a); e.bccMinus.push_back(b);
        if((k==0||k==hz) && (((i==hx)+(j==hy)+(k==hz))&1)) a=b=(a+b)*.5;
        double even=sx[i][0]*sy[j][0]+sx[i][1]*sy[j][1];
        double odd=sx[i][0]*sy[j][1]+sx[i][1]*sy[j][0];
        diagonal+=(a*(even*sz[k][0]+odd*sz[k][1])+b*(even*sz[k][1]+odd*sz[k][0]))*(k&&k<hz?2:1);
    }
    for(int i=0;i<Q;i++) {
        double t=quad.t[i];
        e.nearMean+=quad.w[i]*(t-2*t*t*cheb_eval(e.A,t*t));
    }
    e.nearMean*=gf*rc*rc;
    e.meshSelfOffset=.5*(e.farAtZero+periodic_regular(box)+e.nearMean-diagonal);
    e.bccPairForceRms=std::sqrt(std::max(0.,dot(leg,mul(obj,leg))));
    return e;
}
} // namespace acemd
