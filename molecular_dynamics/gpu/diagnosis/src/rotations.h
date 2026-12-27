#pragma once
// Pack whole columns without splitting either endpoint. One 4-bit word
// describes the entire 32x32 tile. This changes the order of the force terms.
#include "windows.h"

struct Tile {
    unsigned offsets;
    int x;
    array<int,32> y;
};
using Plan=vector<Tile>;

// If offset d is active, group g of Y visits group (g+d)%4 of X.
unsigned allowed(unsigned offsets,int g){
    return ((offsets<<g)|(offsets>>(4-g)))&15u;
}
int lane(int i,int d,int r){
    return 8*((i/8+4-d)%4)+(i+r)%8;
}
void testRotations(){
    for(unsigned word=0;word<16;word++){
        unsigned pairs[32]={};
        for(int d=0;d<4;d++)if(word&(1u<<d))for(int r=0;r<8;r++){
            unsigned visited=0;
            for(int i=0;i<32;i++){
                int j=lane(i,d,r);
                assert(!(visited&(1u<<j)) && !(pairs[j]&(1u<<i)));
                visited|=1u<<j;
                pairs[j]|=1u<<i;
            }
            assert(visited==UINT32_MAX);
        }
        for(int j=0;j<32;j++)for(int i=0;i<32;i++)
            assert(((pairs[j]>>i)&1)==((allowed(word,j/8)>>(i/8))&1));
    }
}

// Every input column, including initially empty ones, may be needed after
// a guard fails. Keep all of them exactly once. For each X, match groups
// of 8 identical masks, then fill larger templates with subsets.
Plan pack(const vector<int>& X,const vector<uint16_t>& Y,const Graph& graph,int nAtoms){
    using Bins=array<vector<int>,16>;
    vector<Bins> bins((nAtoms+31)/32);
    vector<int> capacity(bins.size());
    for(int k=0;k<(int)X.size();k++){
        unsigned mask[32]={};
        for(int r=0;r<32;r++)for(unsigned bits=graph[k][r];bits;bits&=bits-1){
            int i=__builtin_ctz(bits);
            mask[(i+r)%32]|=1u<<(i/8);
        }
        for(int j=0;j<32;j++)bins[X[k]][mask[j]].push_back(Y[32*k+j]);
        capacity[X[k]]++;
    }

    Plan plan;
    for(int x=0;x<(int)bins.size();x++){
        auto& bin=bins[x];
        int remaining=capacity[x];
        for(unsigned word:{0u,1u,3u,5u,7u,15u}){
            while(remaining){
                int available[16],selected[32];
                for(int m=0;m<16;m++)available[m]=bin[m].size();
                bool ok=true;
                for(int j=0;j<32;j++){
                    int mask=allowed(word,j/8);
                    int choice=-1;
                    for(int m=mask;;m=(m-1)&mask){
                        if(available[m] && (choice<0 || __builtin_popcount(m)>__builtin_popcount(choice)))
                            choice=m;
                        if(m==0 || choice==mask)break;
                    }
                    if(choice<0){ok=false;break;}
                    selected[j]=choice;
                    available[choice]--;
                }
                if(!ok)break;
                Tile t{word,x,{}};
                for(int j=0;j<32;j++){
                    int m=selected[j];
                    assert((m & ~allowed(word,j/8))==0);
                    t.y[j]=bin[m].back();
                    bin[m].pop_back();
                }
                plan.push_back(t);
                remaining--;
            }
        }
        assert(!remaining);
        for(auto& b:bin)assert(b.empty());
    }
    assert(plan.size()==X.size());
    return plan;
}

struct Work {
    long skipped=0,rounds=0,expanded=0;
    long histogram[5]={};
};
Work execute(const Plan& plan,const vector<unsigned>& bad){
    Work work;
    for(auto& t:plan){
        unsigned word=t.offsets;
        if(word!=15){
            unsigned out=0;
            for(int j=0;j<32;j++)out|=bad[32*t.x+j]|bad[t.y[j]];
            if(out){
                word=15;
                work.expanded++;
            }
        }
        int count=__builtin_popcount(word);
        work.histogram[count]++;
        work.skipped+=!word;
        work.rounds+=8*count;
    }
    return work;
}
