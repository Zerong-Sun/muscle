// Lossless adaptation of Thaler & Keller, section II.B. The input is
// per-atom promotion slots, not the cluster neighbors used in the paper.
#define LEVELS_LIBRARY
#include "levels.cpp"

struct Packed {
    vector<uint8_t> data;
    vector<unsigned> base{0};
    long ones=0,small=0,large=0;

    void add(const vector<unsigned>& keys) {
        // Use two little-endian bytes for the number of slots in a
        // nonempty bucket. Empty buckets have consecutive equal offsets.
        assert(keys.size()<=65535);
        if(!keys.empty()){
            data.push_back(keys.size()&255);
            data.push_back(keys.size()>>8);
        }
        unsigned prev=0;
        for(size_t first=0;first<keys.size();first+=32){
            unsigned n=min<size_t>(32,keys.size()-first);
            unsigned mask=0;
            vector<unsigned> info,high;
            for(unsigned i=0;i<n;i++){
                unsigned key=keys[first+i]+1;
                assert(key>prev);
                unsigned gap=key-prev;
                prev=key;
                if(gap==1){ones++;continue;}
                mask|=1u<<i;
                if(gap<=9){info.push_back(gap+6);small++;}
                else{
                    large++;
                    int digits=(35-__builtin_clz(gap))/4;
                    info.push_back(digits-1);
                    while(digits--){high.push_back(gap&15);gap>>=4;}
                }
            }
            for(unsigned i=0;i<n;i+=8)data.push_back(mask>>i);
            info.insert(info.end(),high.begin(),high.end());
            if(info.size()%2)info.push_back(0);
            for(size_t j=0;j<info.size();j+=2)data.push_back(info[j]|(info[j+1]<<4));
        }
        base.push_back(data.size());
    }

    vector<unsigned> decode(size_t bucket) const {
        vector<unsigned> out;
        size_t start=base[bucket],end=base[bucket+1];
        if(start==end)return out;
        unsigned length=data.at(start)+256u*data.at(start+1),prev=0;
        start+=2;
        while(out.size()<length){
            unsigned n=min<size_t>(32,length-out.size());
            unsigned mask=0;
            for(unsigned i=0;i<n;i+=8)mask|=unsigned(data.at(start++))<<i;
            auto nibble=[&](size_t j){return (data.at(start+j/2)>>(4*(j%2)))&15u;};
            size_t j=0,k=__builtin_popcount(mask);
            for(unsigned i=0;i<n;i++){
                unsigned gap=1;
                if(mask&(1u<<i)){
                    unsigned code=nibble(j++);
                    if(code>=8)gap=code-6;
                    else{
                        gap=0;
                        for(unsigned t=0;t<=code;t++)gap|=nibble(k++)<<(4*t);
                    }
                }
                prev+=gap;
                out.push_back(prev-1);
            }
            start+=(k+1)/2;
        }
        assert(start==end && out.size()==length);
        return out;
    }
};

// Column-major numbering turns runs of nearby X lanes into small deltas.
// For an X endpoint the row index is implicit. Use separate X and Y
// streams to avoid storing an orientation bit in every slot.
unsigned transform(unsigned s,bool isX){
    unsigned k=s/1024,i=s%32,j=(s/32+i)%32;
    return isX?32*k+j:1024*k+32*j+i;
}
unsigned restore(unsigned u,bool isX,int a){
    unsigned k=isX?u/32:u/1024,i=isX?(a%32):u%32,j=isX?u%32:u/32%32;
    return k*1024+((j+32-i)%32)*32+i;
}

// A stable order for replay: move whole (X, Y[32]) records, never permute
// the 32 lanes. Atomic allocation on the GPU changes inter-block order.
using Starts=array<unsigned,278>;
Starts canonical(vector<int>& X,vector<uint16_t>& Y){
    struct Record { int x; array<uint16_t,32> y; };
    vector<Record> rows(X.size());
    for(size_t k=0;k<X.size();k++){
        rows[k].x=X[k];
        copy_n(Y.begin()+k*32,32,rows[k].y.begin());
    }
    sort(rows.begin(),rows.end(),[](auto& a,auto& b){
        return a.x==b.x ? a.y<b.y : a.x<b.x;
    });
    Starts base{};
    for(size_t k=0;k<rows.size();k++){
        X[k]=rows[k].x;
        copy(rows[k].y.begin(),rows[k].y.end(),Y.begin()+k*32);
        if(!k || X[k]!=X[k-1])base.at(X[k])=32*k;
    }
    return base;
}

vector<vector<unsigned>> makeBins(const Levels& w,const Levels::Events& ref,int bits,int mode,const Starts& bases){
    vector<vector<unsigned>> bins((mode?2:1)*N*ref.width);
    for(auto& e:w.edges){
        int q=w.level(e.gap,bits);
        if(q==0)continue;
        for(int side=0;side<2;side++){
            int a=side?e.b:e.a;
            int key=(a+N*mode*side)*ref.width+q-1;
            unsigned value=mode?transform(e.slot,!side):e.slot;
            if(mode && !side){
                assert(value>=bases[a/32]);
                value-=bases[a/32];
            }
            bins[key].push_back(value);
        }
    }
    return bins;
}

Packed encode(const Levels& w,const Levels::Events& ref,int bits,int mode,const Starts& bases){
    Packed zip;
    auto bins=makeBins(w,ref,bits,mode,bases);
    for(auto& bin:bins){
        if(mode)assert(is_sorted(bin.begin(),bin.end()));
        else sort(bin.begin(),bin.end());
        zip.add(bin);
    }
    return zip;
}

#ifndef DELTAS_LIBRARY
void measure(int seed,int first,int duration,Levels& w,int bits,int mode,const Starts& bases,bool local){
    Levels::Events ref;
    ref.build(w.edges,w.tiles,bits);
    auto zip=encode(w,ref,bits,mode,bases);
    long verified=0;
    for(int b=0;b<N*ref.width;b++){
        vector<unsigned> actual;
        for(int side=0;side<=mode;side++){
            auto batch=zip.decode(b+side*N*ref.width);
            for(auto k:batch){
                if(mode && !side)k+=bases[b/ref.width/32];
                actual.push_back(mode?restore(k,!side,b/ref.width):k);
            }
        }
        auto begin=ref.slots.begin();
        vector<unsigned> plain(begin+ref.offsets[b],begin+ref.offsets[b+1]);
        sort(plain.begin(),plain.end());
        sort(actual.begin(),actual.end());
        assert(actual==plain);
        verified+=actual.size();
    }
    assert(verified==long(ref.slots.size()) && verified==zip.ones+zip.small+zip.large);
    long fixed=128*w.tiles+N;
    long original=fixed+4*(ref.offsets.size()+ref.slots.size());
    long compressed=fixed+4*zip.base.size()+zip.data.size()+(local?sizeof(Starts):0);
    cout<<seed<<','<<first<<','<<duration<<','<<bits<<','<<mode<<','<<verified<<','<<zip.ones
        <<','<<zip.small<<','<<zip.large<<','<<zip.data.size()<<','<<4*zip.base.size()<<','
        <<fixed<<','<<original<<','<<compressed<<'\n';
}

int main(int argc,char** argv){
    assert(argc==2 || (argc==3 && string(argv[2])=="--local"));
    bool local=argc==3 || string(argv[1])=="--sample";
    Starts bases{};
    cout<<"seed,start,steps,bits,split,verified,unit,small,large,payload_B,offset_B,fixed_B,raw_B,coded_B\n";
    auto run=[&](int seed,int first,int duration,Levels& w){
        for(int bits:{2,4})for(int mode=local?1:0;mode<=1;mode++)measure(seed,first,duration,w,bits,mode,bases,local);
    };
    if(string(argv[1])=="--sample"){
        auto h=readn<int>(cin,4);
        auto L=readn<float>(cin,3);
        auto X=readn<int>(cin,h[3]);
        auto Y=readn<uint16_t>(cin,h[3]*32);
        auto v=readn<Point>(cin,N);
        Levels w;
        bases=canonical(X,Y);
        w.build(L,readn<Point>(cin,N),v,X,Y,true);
        run(h[0],h[1],h[2],w);
        return 0;
    }
    for(int seed:{101,202}){
        Levels w;
        int first=-1;
        for(int i=0;i<=128;i++){
            if(i==1)continue;
            string stem=string(argv[1])+"/windows_"+to_string(seed)+"/"+to_string(i);
            ifstream in(stem+".bin",ios::binary);
            auto h=readn<int>(in,3);
            if(!h[1])continue;
            if(first>=0)run(seed,first,h[0]-first,w);
            first=h[0];
            auto box=readn<float>(in,3);
            auto xyz=readn<Point>(in,N);
            in.seekg(468*(8+128),ios::cur);
            auto X=readn<int>(in,h[2]);
            auto Y=readn<uint16_t>(in,32*h[2]);
            ifstream speeds(stem+".vel",ios::binary);
            w=Levels{};
            if(local)bases=canonical(X,Y);
            w.build(box,xyz,readn<Point>(speeds,N),X,Y,true);
        }
    }
}
#endif
