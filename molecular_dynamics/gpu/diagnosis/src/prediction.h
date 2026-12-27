#pragma once
// Fixed-list counterfactuals. All lengths in nm, times in ps. No fast math.
#include "rotations.h"
constexpr int N=8867;
constexpr double guard=0.00002;
using Vec=array<double,3>;
using Frame=vector<Point>;
enum Model { stationary, shifted, tight, cone };
const char* names[]={"fixed","shifted","tight","cone"};

Vec diff(const Point& a,const Point& b,const vector<float>& L) {
    Vec d;
    for(int i=0;i<3;i++){
        d[i]=double(a[i])-b[i];
        d[i]-=nearbyint(d[i]/L[i])*L[i];
    }
    return d;
}
double dot(Vec a,Vec b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
Vec sub(Vec a,Vec b,double t=1){
    for(int i=0;i<3;i++)a[i]-=t*b[i];
    return a;
}
struct Budget {Vec shift; double radius;};
Budget budget(const Point& v,Model m){
    bool light=v[3]>.5;
    double r=light?.060:.019;
    if(m==tight)r=light?.027:.009;
    if(m==cone)r=light?.030:.008;
    double dt=m==stationary?0:(m==cone?.012:.004);
    Vec w={dt*v[0],dt*v[1],dt*v[2]};
    if(m!=cone && dot(w,w)>min(r*r,.034*.034))w={};
    return {w,r};
}
// For the cone, minimize |d+s*w|^2-(R+s*b)^2, s in [0,1].
// Inside the outer list the initial image is unique. Fall back if a
// different image could enter the tube (also covers extreme velocities).
bool possible(Vec d,Budget a,Budget b,Model m,double halfBox){
    Vec w=sub(a.shift,b.shift);
    double R=1+guard, e=a.radius+b.radius;
    if(R+e+sqrt(dot(w,w))>=halfBox)return true;
    if(m!=cone){
        Vec p=sub(d,w,-1);
        return dot(p,p)<=(R+e)*(R+e);
    }
    double A=dot(w,w)-e*e, B=dot(d,w)-R*e, C=dot(d,d)-R*R;
    if(C<=0 || A+2*B+C<=0)return true;
    return A>0 && B<0 && -B<A && A*C<=B*B;
}
bool outside(Vec moved,Budget b,Model m,int step){
    if(m==cone && step>6)return true;
    double t=m==cone?step/6.:1.;
    Vec u=sub(moved,b.shift,t);
    return dot(u,u)>t*t*b.radius*b.radius;
}
void tests(){
    Budget zero={{},0}, fly={{-.20,0,0},0};
    assert(possible({1,0,0},zero,zero,cone,2));
    assert(!possible({1.0001,0,0},zero,zero,cone,2));
    assert(possible({.1,.999,0},fly,zero,cone,2)); // interior minimum
    assert(possible({1.1,0,0},fly,zero,cone,2));
    assert(outside({.0001,0,0},zero,shifted,1));
    assert(outside({},zero,cone,7));
    assert(possible(diff({.1,0,0,0},{3.9,0,0,0},{4,4,4}),zero,zero,cone,2));
    assert(possible({1.1,0,0},{{3,0,0},0},zero,cone,2));
}
#include "thresholds.h"

struct Window {
    Thresholds levels;
    vector<float> L;
    vector<int> X;
    vector<uint16_t> Y;
    Frame start,velocity;
    Plan plans[5];
    Graph outer,inner[4],persistent[4];
    vector<Budget> limits[4];

    void build(){
        int n=X.size();
        double halfBox=*min_element(L.begin(),L.end())/2.;
        assert(halfBox>1.141);
        outer.resize(n);
        for(Model m:{stationary,shifted,tight,cone}){
            inner[m].resize(n);
            for(auto v:velocity)limits[m].push_back(budget(v,m));
        }
        vector<uint8_t> covered(((N+31)/32)*N);
        for(int k=0;k<n;k++)for(int j=0;j<32;j++){
            int b=Y[32*k+j];
            if(b==N)continue;
            assert(b<N && X[k]>=0 && X[k]*32<N);
            auto& slot=covered[X[k]*N+b];
            assert(slot==0);
            slot=1;
            for(int i=0;i<32 && 32*X[k]+i<N;i++){
                int a=32*X[k]+i, r=(32+j-i)%32;
                auto d=diff(start[a],start[b],L);
                if(dot(d,d)>1.14*1.14)continue;
                outer[k][r]|=1u<<i;
                for(Model m:{stationary,shifted,tight,cone})
                    if(possible(d,limits[m][a],limits[m][b],m,halfBox))
                        inner[m][k][r]|=1u<<i;
            }
        }
        for(int m=0;m<4;m++){
            persistent[m]=inner[m];
            plans[m]=pack(X,Y,inner[m],N);
        }
        plans[4]=pack(X,Y,outer,N);
        levels.build(plans[tight],start,limits[tight],L);
    }

    void evaluate(int seed,int first,int step,const Frame& x){
        int n=X.size(),age=step-first;
        vector<Vec> moved;
        for(int a=0;a<N;a++){
            auto d=diff(x[a],start[a],L);
            assert(dot(d,d)<=.07*.07); // otherwise rebuild outer list first
            moved.push_back(d);
        }
        Graph truth(n);
        for(int k=0;k<n;k++)for(int j=0;j<32;j++){
            int b=Y[32*k+j];
            if(b==N)continue;
            for(int i=0;i<32 && 32*X[k]+i<N;i++)
                if(d2(x[32*X[k]+i],x[b],L)<1.)
                    truth[k][(32+j-i)%32]|=1u<<i;
        }
        auto adaptive=levels.replay(plans[tight],moved,limits[tight],X,Y,truth);
        auto original=execute(plans[4],vector<unsigned>(N+32));
        for(Model m:{stationary,shifted,tight,cone}){
            vector<unsigned> bad(N+32);
            int failures=0;
            for(int a=0;a<N;a++){
                bad[a]=outside(moved[a],limits[m][a],m,age);
                failures+=bad[a];
            }
            Score p;
            long coarseRounds=0,flagged=0,rawMiss=0,miss=0,hits=0;
            for(int k=0;k<n;k++){
                auto active=inner[m][k];
                unsigned rows=0,cols=0;
                for(int i=0;i<32;i++){
                    rows|=bad[32*X[k]+i]<<i;
                    cols|=bad[Y[32*k+i]]<<i;
                }
                // Recover exactly the outer candidates incident to a failed
                // endpoint. A bitwise union cannot duplicate an edge.
                if(rows|cols)flagged++;
                for(int r=0;r<32;r++){
                    unsigned recover=rows|cols;
                    unsigned w=truth[k][r];
                    rawMiss+=__builtin_popcount(w&~active[r]);
                    active[r]|=outer[k][r]&recover;
                    persistent[m][k][r]|=active[r];
                    miss+=__builtin_popcount(w&~active[r]);
                    hits+=__builtin_popcount(w);
                    cols=(cols>>1)|(cols<<31);
                }
                // Alternative with no online rescheduling: fall back to
                // the original 32 rotations for any flagged tile.
                auto tile=tileScore(active);
                coarseRounds+=(rows|cols)?32:tile.ordered;
                p.hits+=tile.hits;
                p.used+=tile.used;
                p.ordered+=tile.ordered;
            }
            assert(!miss);
            auto saved=score(persistent[m]);
            auto work=execute(plans[m],bad);
            cout<<seed<<','<<first<<','<<step<<','<<names[m]<<','<<n<<','<<hits
                <<','<<failures<<','<<flagged<<','<<rawMiss<<','<<miss
                <<','<<p.hits<<','<<p.used<<','<<p.ordered<<','<<coarseRounds<<','<<saved.hits<<','<<saved.ordered
                <<','<<work.rounds<<','<<work.expanded;
            for(long num:work.histogram)cout<<','<<num;
            cout<<','<<original.rounds<<','<<adaptive.rounds<<','<<adaptive.skipped<<'\n';
        }
    }
};
