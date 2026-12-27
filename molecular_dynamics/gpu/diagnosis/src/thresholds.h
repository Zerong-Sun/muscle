#pragma once
// Use bits 0..8 for X, then four 5-bit lower bounds. 31 means no
// outer-list edge in this offset. This version assumes a static box.
struct Thresholds {
    vector<uint32_t> words;
    // Verification-only reverse lookup. Not needed for execution.
    vector<int> destination;

    static int level(double s){
        return int(clamp(floor(s*8),0.,30.));
    }
    void build(const Plan& plan,const Frame& start,const vector<Budget>& budget,
               const vector<float>& box){
        destination.assign(((N+31)/32)*N,-1);
        for(const Tile& t:plan){
            int q[4]={31,31,31,31};
            for(int j=0;j<32;j++){
                int b=t.y[j];
                if(b==N)continue;
                int& target=destination[N*t.x+b];
                assert(target<0);
                target=4*words.size()+j/8;
                for(int i=0;i<32 && 32*t.x+i<N;i++){
                    int a=32*t.x+i;
                    auto d=diff(start[a],start[b],box);
                    if(dot(d,d)>1.14*1.14)continue;
                    auto p=sub(d,sub(budget[b].shift,budget[a].shift));
                    double s=(sqrt(dot(p,p))-1-guard)/(budget[a].radius+budget[b].radius);
                    int offset=(i/8+4-j/8)%4;
                    q[offset]=min(q[offset],level(s));
                }
            }
            uint32_t word=t.x;
            for(int d=0;d<4;d++)word|=uint32_t(q[d])<<(9+5*d);
            words.push_back(word);
        }
    }

    Work replay(const Plan& plan,const vector<Vec>& moved,const vector<Budget>& budget,
                const vector<int>& X,const vector<uint16_t>& Y,const Graph& truth){
        vector<int> levels(N+32);
        for(int a=0;a<N;a++){
            auto u=sub(moved[a],budget[a].shift);
            levels[a]=level(sqrt(dot(u,u))/budget[a].radius);
        }
        vector<unsigned> enabled;
        Work work;
        for(int k=0;k<(int)plan.size();k++){
            int x=words[k]&511, peak=0;
            assert(x==plan[k].x);
            for(int j=0;j<32;j++)
                peak=max({peak,levels[32*x+j],levels[plan[k].y[j]]});
            unsigned mask=0;
            for(int d=0;d<4;d++){
                int q=(words[k]>>(9+5*d))&31;
                if(peak>=q)mask|=1u<<d;
            }
            enabled.push_back(mask);
            work.rounds+=8*__builtin_popcount(mask);
            work.skipped+=(mask==0);
        }
        // Only now inspect the true hits, mapped to their new tiles.
        for(int k=0;k<(int)X.size();k++)for(int r=0;r<32;r++){
            for(unsigned bits=truth[k][r];bits;bits&=bits-1){
                int i=__builtin_ctz(bits),j=(i+r)%32;
                int target=destination[N*X[k]+Y[32*k+j]];
                assert(target>=0);
                int d=(i/8+4-target%4)%4;
                assert(enabled[target/4]&(1u<<d));
            }
        }
        return work;
    }
};
