// Offline geometry only, fixed orthorhombic Villin case. Build without fast-math.
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
#include <array>
#include <string>
#include <cassert>
using namespace std;
constexpr int N=8867,B=(N+31)/32,E=468;
template<class T> vector<T> take(ifstream& f,int count) {
    vector<T> items(count);
    f.read((char*)items.data(),items.size()*sizeof(T));
    assert(f);
    return items;
}
int main(int argc,char** argv) {
  cout<<"mode,seed,frame,step,rebuild,tiles,pad_cols,empty_cols,active_cols,empty_tiles,empty_rot,ordinary_hits,excluded_tile_hits,all_hits,missing,duplicate,degree_sum,ordered_sum";
  for(int h:{32,16,8,4,2,1}) cout<<",inc"<<h<<",packs"<<h;
#ifdef HALVES
  cout<<",paired_tiles,rounds,skipped_hits";
#endif
#ifdef TIERS
  cout<<",expanded,late_tiles,skipped_tiles,late_hits,skipped_hits";
#endif
  cout<<"\n";
  for(int file=1;file<argc;file++) {
    string path=argv[file];
    auto start=path.rfind('/');
    string dir=path.substr(0,start);
    dir=dir.substr(dir.rfind('/')+1);
    ifstream f(path,ios::binary);
    auto hdr=take<int32_t>(f,3);
    int nt=hdr[2];
    assert(nt>0 && nt<100000);
    auto L=take<float>(f,3);
    auto x=take<array<float,4>>(f,N);
    auto exc=take<array<int32_t,2>>(f,E);
    auto flags=take<uint32_t>(f,E*32);
    auto t=take<int32_t>(f,nt);
    auto y=take<uint16_t>(f,nt*32);
#ifdef HALVES
    vector<bool> paired(nt);
    int numPaired=0,skippedHits=0;
    for(int k=0;k<nt;k++){
        assert(t[k]>=0 && t[k]<1024);
        paired[k]=t[k]&512;
        numPaired+=paired[k];
        t[k]&=511;
    }
#endif
#ifdef TIERS
    int expanded=(t.front()>>10),numLate=0,lateHits=0;
    vector<bool> late(nt);
    assert(expanded<=1 && expanded>=0);
    for(int k=0;k<nt;k++){
        assert(t[k]>>10==expanded);
        late[k]=t[k]&512;
        numLate+=late[k];
        t[k]&=511;
    }
#endif
    assert(f.peek()==EOF);
    auto hit=[&](int a,int b){
        double r2=0;
        for(int d=0;d<3;d++){
            double u=double(x[a][d])-x[b][d];
            u-=nearbyint(u/L[d])*L[d];
            r2+=u*u;
        }
        return r2<1.;
    };
    vector<int> ex(B*B,-1);
    for(int k=0;k<E;k++) ex[exc[k][0]*B+exc[k][1]]=k;
    vector<uint8_t> cover(B*N);
    vector<vector<int>> cnt(6,vector<int>(B*32));
    int degree=0,ordered=0;
    int pads=0,empty=0,tiles0=0,rot0=0,ordinary=0;
    for(int k=0;k<nt;k++){
        unsigned used=0, edges[32]={};
        int dx[32]={},dy[32]={},depthX[32]={},depthY[32]={};
        int a=32*t[k];
        assert(a>=0 && a<N);
        for(int j=0;j<32;j++){
            int b=y[k*32+j];
            if(b==N){pads++;continue;}
            assert(b<N && !cover[t[k]*N+b]);
            cover[t[k]*N+b]=1;
            assert(ex[max(t[k],b/32)*B+min(t[k],b/32)]==-1);
            unsigned m=0;
            for(int i=0;i<32 && a+i<N;i++)if(hit(a+i,b)){
#ifdef HALVES
                skippedHits+=paired[k] && (i/16!=j/16);
#endif
#ifdef TIERS
                lateHits+=late[k];
#endif
                m|=1u<<i;
                int r=(32+j-i)%32;
                used|=1u<<r;
                edges[r]|=1u<<i;
                dx[i]++;dy[j]++;
            }
            ordinary+=__builtin_popcount(m);
            if(!m){empty++;continue;}
            for(int l=0,h=32;h;l++,h/=2)
                for(int i=0;i<32;i+=h)
                    if((m>>i)&(0xffffffffu>>(32-h)))cnt[l][(a+i)/h]++;
        }
        // Each endpoint has a chain in rotation order. Equal-depth edges are independent.
        for(int r=0;r<32;r++) for(unsigned set=edges[r];set;set&=set-1){
            int i=__builtin_ctz(set),j=(i+r)%32;
            depthX[i]=depthY[j]=1+max(depthX[i],depthY[j]);
        }
        int d=max(*max_element(dx,dx+32),*max_element(dy,dy+32));
        int depth=*max_element(depthX,depthX+32);
        assert(d<=depth && depth<=__builtin_popcount(used));
        degree+=d;ordered+=depth;
        tiles0+=used==0;
        rot0+=32-__builtin_popcount(used);
    }
    int all=0,exception=0,miss=0,dup=0;
    for(int a=0;a<N;a++)for(int b=0;b<a;b++){
        if(!hit(a,b))continue;
        int k=ex[a/32*B+b/32];
        if(k>=0 && !(flags[k*32+a%32] & (1u<<(b%32))))continue;
        all++;exception+=k>=0;
        int mult=(k>=0)+cover[a/32*N+b]+cover[b/32*N+a];
        miss+=mult==0;dup+=mult>1;
    }
    assert(!miss && !dup && ordinary+exception==all);
    cout<<dir.substr(0,dir.find('_'))<<','<<dir.substr(dir.find('_')+1)<<','<<stoi(path.substr(start+1));
    for(int n:{hdr[0],hdr[1],nt,pads,empty,nt*32-pads-empty,tiles0,rot0,ordinary,exception,all,miss,dup,degree,ordered})cout<<','<<n;
    for(auto& v:cnt){
        int inc=0,packs=0;
        for(int n:v){inc+=n;packs+=(n+31)/32;}
        if(&v==&cnt.front())assert(inc==nt*32-pads-empty && packs<=nt);
        if(&v==&cnt.back())assert(inc==ordinary);
        cout<<','<<inc<<','<<packs;
    }
#ifdef HALVES
    cout<<','<<numPaired<<','<<32*nt-16*numPaired<<','<<skippedHits;
    assert(!skippedHits);
#endif
#ifdef TIERS
    assert(expanded || !lateHits);
    cout<<','<<expanded<<','<<numLate<<','<<(expanded?0:numLate)<<','<<lateHits<<','<<(expanded?0:lateHits);
#endif
    cout<<endl;
  }
}
