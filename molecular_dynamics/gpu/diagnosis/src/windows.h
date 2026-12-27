#pragma once
// Test reuse in complete rebuild intervals. Each word is one rotation over 32 lanes.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <cassert>
#include <string>
#include <vector>
using namespace std;
using Point=array<float,4>;
using Graph=vector<array<unsigned,32>>;
template<class T>vector<T> readn(istream& f,int n){
    vector<T> v(n); f.read((char*)v.data(),n*sizeof(T)); assert(f);return v;
}
double d2(const Point& a,const Point& b,const vector<float>& L){
    double d=0;
    for(int i=0;i<3;i++){
        double u=double(a[i])-b[i];
        u-=nearbyint(u/L[i])*L[i];
        d+=u*u;
    }
    return d;
}
struct Score {long hits=0,used=0,ordered=0;};
Score tileScore(const array<unsigned,32>& row){
    Score sum;
    int dx[32]={},dy[32]={};
    for(int r=0;r<32;r++){
        unsigned w=row[r];
        sum.used+=w!=0;sum.hits+=__builtin_popcount(w);
        for(;w;w&=w-1){
            int i=__builtin_ctz(w),j=(i+r)%32;
            dx[i]=dy[j]=1+max(dx[i],dy[j]);
        }
    }
    sum.ordered+=*max_element(dx,dx+32);
    return sum;
}
Score score(const Graph& g){
    Score sum;
    for(auto& row:g){
        auto t=tileScore(row);
        sum.hits+=t.hits;
        sum.used+=t.used;
        sum.ordered+=t.ordered;
    }
    return sum;
}
