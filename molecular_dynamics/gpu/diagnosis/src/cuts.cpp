// Fixed orthorhombic Villin outer lists. Evaluate 16 cyclic cuts of the
// 32 X lanes, and a spatial split, using only coordinates at rebuild.
#include "windows.h"

constexpr int N = 8867, B = (N+31)/32;
using Counts = array<int,17>;

// Shift s in [0,15] contains every set bit in its non-wrapping first half
// iff last-15 <= s <= first. Swapping halves gives the complementary test.
void interval(Counts& diff, unsigned mask) {
    assert(mask);
    int l=max(0,31-__builtin_clz(mask)-15);
    int r=min(15,__builtin_ctz(mask));
    if(l<=r){diff[l]++;diff[r+1]--;}
}

int capacity(int l,int r,int p){
    return min({(l+p)/16,(r+p)/16,(l+r+p)/32});
}

struct Split {
    unsigned left;
    int L=0,R=0,P=0,both=0;
    int paired() const {return capacity(L,R,P);}
};

Split scoreCut(const vector<unsigned>& masks,unsigned left) {
    Split t{left};
    assert(__builtin_popcount(left)==16);
    for(unsigned m:masks){
        if(!m)t.P++;
        else if(!(m&~left))t.L++;
        else if(!(m&left))t.R++;
        else t.both++;
    }
    return t;
}

// Explicitly construct the proposed 16-round tiles. Prove coverage by
// checking row masks and a bijection on source column slots (including padding).
void verify(const vector<unsigned>& masks,const Split& cut){
    vector<int> L,R,P,rest;
    for(int j=0;j<(int)masks.size();j++){
        unsigned m=masks[j];
        if(!m)P.push_back(j);
        else if(!(m&~cut.left))L.push_back(j);
        else if(!(m&cut.left))R.push_back(j);
        else rest.push_back(j);
    }
    vector<int> seen(masks.size());
    for(int k=0;k<cut.paired();k++)for(int j=0;j<32;j++){
        auto& available=j<16?L:R;
        auto& pick=available.empty()?P:available;
        assert(!pick.empty());
        int b=pick.back();
        pick.pop_back();
        seen[b]++;
        assert(!(masks[b] & (j<16?~cut.left:cut.left)));
    }
    for(auto* v:{&L,&R,&P,&rest})for(int b:*v)seen[b]++;
    for(int n:seen)assert(n==1);
    int need=16*(cut.paired()+1);
    assert(max(0,need-cut.L)+max(0,need-cut.R)>cut.P);
}

array<unsigned,3> axes(int x,const vector<Point>& points,const vector<float>& box) {
    array<unsigned,3> out={};
    for(int d=0;d<3;d++){
        array<pair<double,int>,32> projection;
        for(int i=0;i<32;i++){
            double u=1e10;
            if(32*x+i<N){
                u=double(points[32*x+i][d])-points[32*x][d];
                u-=nearbyint(u/box[d])*box[d];
            }
            projection[i]={u,i};
        }
        sort(projection.begin(),projection.end());
        for(int i=0;i<16;i++)out[d]|=1u<<projection[i].second;
    }
    return out;
}

void summarize(int seed,int start,int duration,int x,const vector<unsigned>& masks,
               const vector<Point>& points,const vector<float>& box) {
    Counts a={},b={};
    int empty=0;
    long hits=0;
    for(unsigned m:masks){
        if(!m){empty++;continue;}
        interval(a,m);
        interval(b,(m<<16)|(m>>16));
        hits+=__builtin_popcount(m);
    }
    int l=0,r=0,best=-1,shift=0;
    for(int s=0;s<16;s++){
        l+=a[s];r+=b[s];
        int n=capacity(l,r,empty);
        // Independent exhaustive test of the two interval counters.
        Split check=scoreCut(masks,0xffffu<<s);
        assert(check.L==l && check.R==r && n==check.paired());
        if(n>best){best=n;shift=s;}
    }
    Split origin=scoreCut(masks,65535),cyclic=scoreCut(masks,0xffffu<<shift);
    Split chosen=cyclic;
    int axis=0;
    auto spatial=axes(x,points,box);
    for(int k=0;k<3;k++){
        auto t=scoreCut(masks,spatial[k]);
        if(t.paired()>chosen.paired()){chosen=t;axis=k+1;}
    }
    verify(masks,origin);verify(masks,cyclic);verify(masks,chosen);
    cout<<seed<<','<<start<<','<<duration<<','<<x<<','<<masks.size()/32<<','<<hits<<','<<empty
        <<','<<origin.L<<','<<origin.R<<','<<origin.paired()
        <<','<<shift<<','<<cyclic.L<<','<<cyclic.R<<','<<cyclic.paired()
        <<','<<axis<<','<<chosen.left<<','<<chosen.L<<','<<chosen.R<<','<<chosen.paired()<<'\n';
}

int main(int argc,char** argv){
    assert(argc==2);
    for(int a=0;a<80;a++)for(int b=0;b<80;b++)for(int p=0;p<32;p++){
        int n=0;
        while(max(0,16*(n+1)-a)+max(0,16*(n+1)-b)<=p)n++;
        assert(n==capacity(a,b,p));
    }
    cout<<"seed,start,steps,x,tiles,candidates,empty,left,right,fixed_pairs,shift,cyclic_left,cyclic_right,cyclic_pairs,axis,chosen_mask,chosen_left,chosen_right,chosen_pairs\n";
    for(int seed:{101,202}){
        vector<Point> initial;
        vector<float> box;
        vector<vector<unsigned>> bins(B);
        int start=-1;
        for(int f=0;f<=128;f++){
            if(f==1)continue;
            ifstream file(string(argv[1])+"/windows_"+to_string(seed)+"/"+to_string(f)+".bin",ios::binary);
            auto h=readn<int>(file,3);
            if(!h[1])continue;
            if(start>=0)for(int x=0;x<B;x++)if(!bins[x].empty())
                summarize(seed,start,h[0]-start,x,bins[x],initial,box);
            start=h[0];
            box=readn<float>(file,3);
            initial=readn<Point>(file,N);
            file.seekg(468*(8+128),ios::cur);
            auto X=readn<int>(file,h[2]);
            auto Y=readn<uint16_t>(file,32*h[2]);
            bins.assign(B,{});
            for(int k=0;k<h[2];k++)for(int j=0;j<32;j++){
                int atom=Y[32*k+j],x=X[k];
                assert(x>=0 && x<B && atom<=N);
                unsigned m=0;
                if(atom<N)for(int i=0;i<32 && 32*x+i<N;i++)
                    if(d2(initial[32*x+i],initial[atom],box)<=1.14*1.14)m|=1u<<i;
                bins[x].push_back(m);
            }
        }
    }
}
