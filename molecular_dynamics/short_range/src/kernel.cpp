// Compile via run.sh. Link the installed OpenMM CPU plugin, not a replacement MD engine.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numeric>
#include <random>
#include <vector>
#include "openmm/internal/vectorize.h"
using namespace std;
struct alignas(64) Count { int pbc=0, groups=0, active=0, lj=0, valid=0, ljvalid=0; };
static vector<Count> stats;
// Keep the boundary values live without introducing a per-pair memory write.
inline void hold(fvec4 value) { asm volatile("" :: "w"(static_cast<float32x4_t>(value))); }
#include "stage.h"
using namespace OpenMM;
extern CpuNonbondedForce* createCpuNonbondedForceVec(const CpuNeighborList&);
int main() {
    ifstream in("snap.dat");
    int n, m; double side[3];
    in>>n>>m>>side[0]>>side[1]>>side[2];
    if (!in || n!=8867) return 1;
    Vec3 box[3] = {};
    for(int d=0;d<3;d++) box[d][d]=side[d];
    AlignedArray<float> posq(4*n);
    vector<Vec3> pos(n);
    vector<pair<float,float>> params(n);
    vector<float> c6(n);
    vector<set<int>> excl(n);
    for(int i=0;i<n;i++){
        for(int d=0;d<3;d++){
            double x; in>>x; pos[i][d]=x;
            posq[4*i+d]=x-floor(x/side[d])*side[d];
        }
        double sig,eps; in>>posq[4*i+3]>>sig>>eps;
        params[i]={float(0.5*sig), float(2*sqrt(eps))};
        c6[i]=8*pow(params[i].first,3)*params[i].second;
    }
    for(int i=0;i<m;i++){
        int a,b; in>>a>>b; excl[a].insert(b); excl[b].insert(a);
    }
    if (!in) return 2;
    ThreadPool pool(2), serial(1);
    CpuNeighborList list(4);
    list.computeNeighborList(n,posq,excl,box,true,1.25f,pool);
    stats.resize(list.getNumBlocks());
    for(int b=0;b<list.getNumBlocks();b++){
        if (list.getBlockNeighbors(b).size()!=list.getBlockExclusions(b).size()) return 3;
    }
    vector<AlignedArray<float>> force(2);
    for(auto& f:force) f.resize(4*n);
    vector<unique_ptr<CpuNonbondedForce>> kernels;
    auto add=[&](CpuNonbondedForce* p){
        int grid[3]={42,40,36};
        p->setUseCutoff(1,78.3);
        p->setPeriodic(box); p->setPeriodicExceptions(false);
        p->setUsePME(3.12341327434f,grid); kernels.emplace_back(p);
    };
    #define MAKE(I) add(new StageKernel<fvec4,I>(list))
    MAKE(0); MAKE(1); MAKE(2); MAKE(3); MAKE(4); MAKE(5); MAKE(6); MAKE(7);
    MAKE(8); MAKE(9); MAKE(10); MAKE(11); MAKE(12);
    add(createCpuNonbondedForceVec(list)); // 13, original plugin
    MAKE(7); // 14, forces and energy
    MAKE(15); MAKE(16); MAKE(17); MAKE(18); MAKE(19);
    const vector<string> labels={"dispatch","iterate","geometry","rsqrt","lj","ewald","i_force","full","counter","indexed","omit_lj","omit_coul","specialized","plugin","energy","position","wrap","r2","mask","indexed_geometry"};
    auto calc=[&](int id, ThreadPool& threads){
        double energy=0;
        kernels[id]->calculateDirectIxn(n,&posq[0],pos,params,c6,excl,force,id==14?&energy:nullptr,threads);
    };
    auto clear=[&](){ for(auto& f:force) fill_n(&f[0],4*n,0.0f); };
    auto evaluate=[&](int id){
        clear(); calc(id,serial);
        vector<double> v;
        for(int i=0;i<4*n;i++) if(i%4!=3) v.push_back(force[0][i]);
        return v;
    };
    auto ref=evaluate(13);
    ofstream check("ommdata/accuracy.csv");
    check<<"variant,relative_l2,max_abs,reference_l2\n"<<setprecision(10);
    for(int id:{7,8,9,12,14}){
        auto v=evaluate(id);
        double rr=0,dd=0,peak=0;
        for(size_t i=0;i<ref.size();i++){
            double d=ref[i]-v[i]; rr+=ref[i]*ref[i]; dd+=d*d; peak=max(peak,abs(d));
        }
        check<<labels[id]<<","<<sqrt(dd/rr)<<","<<peak<<","<<sqrt(rr)<<endl;
        if (!(rr>0 && sqrt(dd/rr)<1e-5)) return 4;
    }
    ofstream counters("ommdata/blocks.csv");
    counters<<"block,pbc,groups,active_groups,lj_groups,valid_lanes,valid_lj_lanes\n";
    for(size_t i=0;i<stats.size();i++){
        auto c=stats[i];
        if (c.groups!=list.getBlockNeighbors(i).size()) return 5;
        counters<<i<<","<<c.pbc<<","<<c.groups<<","<<c.active<<","<<c.lj<<","<<c.valid<<","<<c.ljvalid<<"\n";
    }
    counters.close();
    ofstream out("ommdata/times.csv");
    out<<"round,variant,ms\n"<<setprecision(10);
    vector<int> ids={0,1,2,3,4,5,6,7,9,10,11,12,13,14,15,16,17,18,19};
    mt19937 rng(20261227);
    for(int r=-1;r<21;r++){
        shuffle(ids.begin(),ids.end(),rng);
        for(int id:ids){
            clear(); calc(id,pool);
            constexpr int batch=8;
            auto start=chrono::steady_clock::now();
            for(int k=0;k<batch;k++) calc(id,pool);
            double ms=chrono::duration<double,milli>(chrono::steady_clock::now()-start).count()/batch;
            if(r>=0) out<<r<<","<<labels[id]<<","<<ms<<endl;
        }
    }
}
