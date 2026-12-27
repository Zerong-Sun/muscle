// Replay the exact same 4-bit outcomes with and without a data-dependent jump.
// Empty asm prevents if-conversion. This loop has no force or distance computation.
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <array>
#include <vector>
using namespace std;
using bytes=vector<unsigned char>;
template<bool Branch>
__attribute__((noinline)) unsigned replay(const bytes& data) {
    unsigned n=0;
    for(unsigned char c:data) {
        int b=(c!=0);
        if constexpr(Branch) {
            if(b) { asm volatile(""::"r"(b)); n++; }
        } else {
            asm volatile(""::"r"(b)); n+=b;
        }
    }
    return n;
}
int main(){
    ifstream in("screen.bits",ios::binary);
    bytes original((istreambuf_iterator<char>(in)),istreambuf_iterator<char>());
    mt19937 gen(67);
    bytes sorted=original, randomOrder=original,local=original;
    shuffle(randomOrder.begin(),randomOrder.end(),gen);
    sort(sorted.begin(),sorted.end());
    for(size_t i=0;i<local.size();i+=256)
        sort(local.begin()+i,local.begin()+min(i+256,local.size()));
    const array<const bytes*,4> arrays{&original,&sorted,&randomOrder,&local};
    const char* label[]={"original","sorted","shuffled","chunk256"};
    unsigned valid=count_if(original.begin(),original.end(),[](int b){return b!=0;});
    if(original.empty())return 1;
    ofstream out("replay.csv");
    out<<"round,order,branch,groups,valid,transitions,ms\n";
    array<int,8> order{0,1,2,3,4,5,6,7};
    for(int r=-1;r<31;r++){
        shuffle(order.begin(),order.end(),gen);
        for(int code:order){
            int id=code/2,branch=code%2;
            const auto& v=*arrays[id];
            int flips=0;
            for(size_t i=1;i<v.size();i++) flips+=(!v[i])!=(!v[i-1]);
            auto t=chrono::steady_clock::now();
            unsigned sum=0;
            for(int j=0;j<8;j++)sum+=branch?replay<true>(v):replay<false>(v);
            const double ms=chrono::duration<double,milli>(chrono::steady_clock::now()-t).count()/8;
            if(sum!=valid*8)return 2;
            if(r>=0)out<<r<<","<<label[id]<<","<<branch<<","<<v.size()<<","<<valid<<","<<flips<<","<<ms<<"\n";
        }
    }
}
