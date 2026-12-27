// A monotone inner list: a pair can be activated once per outer-list lifetime.
// Inputs to build() are available at rebuild. Later positions only change atom
// levels and validate the activated edges. Fixed orthorhombic Villin case.
#include "prediction.h"

struct Edge {
    int a,b;
    unsigned slot;
    double gap;
};

struct Levels {
    vector<float> box;
    Frame start;
    vector<Budget> limit;
    vector<Edge> edges;
    int tiles;
    void build(vector<float> L, Frame initial, const Frame& v, const vector<int>& X,
               const vector<uint16_t>& Y, bool shiftedCenter) {
        box=std::move(L);
        start=std::move(initial);
        tiles=X.size();
        // At most 0.14 nm of relative motion and 0.054 nm of center shift.
        assert(*min_element(box.begin(),box.end())>2*1.20);
        for(auto speed:v){
            auto t=budget(speed,tight);
            if(!shiftedCenter)t.shift={};
            limit.push_back(t);
        }
        for(int k=0;k<tiles;k++)for(int j=0;j<32;j++){
            int b=Y[32*k+j];
            if(b==N)continue;
            assert(b<N);
            for(int i=0;i<32 && 32*X[k]+i<N;i++){
                int a=32*X[k]+i;
                auto d=diff(start[a],start[b],box);
                if(dot(d,d)>1.14*1.14)continue;
                auto p=sub(d,sub(limit[b].shift,limit[a].shift));
                double gap=(sqrt(dot(p,p))-1-guard)/(limit[a].radius+limit[b].radius);
                unsigned slot=1024*k+32*((j+32-i)%32)+i;
                edges.push_back({a,b,slot,gap});
            }
        }
    }

    static int level(double s,int bits){
        return clamp(int(floor(s*(1<<(bits-1)))),0,(1<<bits)-1);
    }

    // A bucket owns all outer-list positions activated when one atom
    // reaches one level. Slot ids are stored twice, once per endpoint.
    struct Events {
        int width;
        vector<unsigned> offsets,slots;
        vector<uint8_t> current;
        Graph active;
        long visits=0,promotions=0,enabled=0;
        void activate(unsigned slot){
            unsigned& w=active[slot/1024][slot/32%32];
            unsigned bit=1u<<(slot%32);
            enabled+=!(w&bit);
            w|=bit;
        }
        void build(const vector<Edge>& edges,int tiles,int bits){
            width=(1<<bits)-1;
            active.resize(tiles);
            current.resize(N);
            offsets.resize(N*width+1);
            for(auto& e:edges){
                int q=level(e.gap,bits);
                if(!q)activate(e.slot);
                else{
                    offsets[e.a*width+q]++;
                    offsets[e.b*width+q]++;
                }
            }
            for(size_t k=1;k<offsets.size();k++)offsets[k]+=offsets[k-1];
            slots.resize(offsets.back());
            auto next=offsets;
            for(auto& e:edges){
                int q=level(e.gap,bits);
                if(q){
                    slots[next[e.a*width+q-1]++]=e.slot;
                    slots[next[e.b*width+q-1]++]=e.slot;
                }
            }
        }
        void update(int a,int q){
            if(q<=current[a])return;
            promotions++;
            int base=a*width;
            for(unsigned k=offsets[base+current[a]];k<offsets[base+q];k++){
                activate(slots[k]);
                visits++;
            }
            current[a]=q;
        }
    };

    void evaluate(int seed,int first,bool shiftedCenter,const vector<Frame>& frames){
        array<Events,4> plans;
        for(int b=0;b<4;b++)plans[b].build(edges,tiles,b+1);
        vector<double> peak(N);
        vector<bool> seen(edges.size());
        long hits=0,sums[4]={},misses[4]={};
        for(auto& f:frames){
            for(int a=0;a<N;a++){
                auto d=diff(f[a],start[a],box);
                assert(dot(d,d)<=.07*.07);
                auto u=sub(d,limit[a].shift);
                double s=sqrt(dot(u,u))/limit[a].radius;
                for(int b=0;b<4;b++)plans[b].update(a,level(s,b+1));
                peak[a]=max(peak[a],s);
            }
            for(int b=0;b<4;b++)sums[b]+=plans[b].enabled;

            // Verification only. Compare the event stream against a dense
            // threshold test, then check actual hits from current coordinates.
            for(size_t t=0;t<edges.size();t++){
                const Edge& e=edges[t];
                double s=max(peak[e.a],peak[e.b]);
                bool hit=d2(f[e.a],f[e.b],box)<1.;
                if(hit){hits++;seen[t]=true;}
                for(int b=0;b<4;b++){
                    auto& graph=plans[b].active;
                    bool on=graph[e.slot/1024][e.slot/32%32]&(1u<<(e.slot%32));
                    assert(on==(level(s,b+1)>=level(e.gap,b+1)));
                    misses[b]+=hit && !on;
                }
            }
        }
        int total=count(seen.begin(),seen.end(),true);
        for(int b=0;b<4;b++){
            auto& p=plans[b];
            auto out=score(p.active);
            assert(misses[b]==0 && out.hits==p.enabled && out.hits>=total);
            size_t bytes=4*(p.offsets.size()+p.slots.size())+128*tiles+N;
            cout<<seed<<','<<first<<','<<frames.size()<<','<<shiftedCenter<<','<<b+1<<','
                <<edges.size()<<','<<total<<','<<p.promotions<<','<<sums[b]<<','<<hits<<','
                <<misses[b]<<','<<out.hits<<','<<out.ordered<<','<<p.slots.size()<<','
                <<p.visits<<','<<bytes<<'\n';
        }
    }
};

#ifndef LEVELS_LIBRARY
int main(int argc,char** argv){
    assert(argc==2);
    tests();  // cutoff, alternative periodic images and displacement guards
    for(int b=1;b<=4;b++){
        int top=(1<<b)-1;
        double unit=1./(1<<(b-1));
        assert(Levels::level(-1,b)==0 && Levels::level(3,b)==top);
        for(int k=1;k<=top;k++){
            assert(Levels::level(k*unit,b)==k);
            assert(Levels::level(nextafter(k*unit,0.),b)==k-1);
        }
        Levels::Events test;
        test.build({{0,1,31,0},{0,2,32,unit},{1,2,1023,3}},1,b);
        assert(test.enabled==1);
        test.update(2,top);  // jump across all intermediate levels
        test.update(2,0);    // falling back does not disarm the pair
        assert(test.enabled==3 && test.visits==2);
        test.update(0,top);
        test.update(1,top);  // same two edges, opposite endpoints
        assert(test.enabled==3 && test.visits==4 && score(test.active).hits==3);
    }
    cout<<"seed,start,steps,shifted,bits,outer,truth_union,promotions,candidate_sum,hit_sum,misses,active_union,ordered_union,slots,visits,bytes\n";
    if(string(argv[1])=="--sample"){
        auto h=readn<int>(cin,4);
        auto L=readn<float>(cin,3);
        auto X=readn<int>(cin,h[3]);
        auto Y=readn<uint16_t>(cin,h[3]*32);
        auto v=readn<Point>(cin,N);
        vector<Frame> frames{readn<Point>(cin,N)};
        array<Levels,2> models;
        for(int m=0;m<2;m++)models[m].build(L,frames[0],v,X,Y,m);
        for(int age=1;age<h[2];age++)frames.push_back(readn<Point>(cin,N));
        assert(cin.peek()==EOF);
        for(int m=0;m<2;m++)models[m].evaluate(h[0],h[1],m,frames);
        return 0;
    }
    for(int seed:{101,202}){
        vector<Frame> frames;
        array<Levels,2> models;
        int first=-1;
        for(int i=0;i<=128;i++){
            if(i==1)continue;
            string stem=string(argv[1])+"/windows_"+to_string(seed)+"/"+to_string(i);
            ifstream file(stem+".bin",ios::binary);
            auto h=readn<int>(file,3);
            auto box=readn<float>(file,3);
            auto xyz=readn<Point>(file,N);
            assert(h[0]==max(0,i-1));
            if(h[1]){
                if(first>=0)for(int m=0;m<2;m++)
                    models[m].evaluate(seed,first,m,frames);
                first=h[0];
                frames.clear();
                file.seekg(468*(8+128),ios::cur);
                auto X=readn<int>(file,h[2]);
                auto Y=readn<uint16_t>(file,32*h[2]);
                ifstream speeds(stem+".vel",ios::binary);
                auto v=readn<Point>(speeds,N);
                models={};
                for(int m=0;m<2;m++)models[m].build(box,xyz,v,X,Y,m);
            }
            assert(first>=0 && models[0].box==box);
            frames.push_back(xyz);
        }
    }
}
#endif
