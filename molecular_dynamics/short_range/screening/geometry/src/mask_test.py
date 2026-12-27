"""Exhaustively test NEON shuffle masks and exercise tails on the actual generated C++."""
from pathlib import Path
from subprocess import run
import sys
src=Path(__file__).resolve().parent
run([sys.executable,src/'kernel.py','scratch'],check=True)
s=Path('include/CpuNonbondedForceFvec.h').read_text()
snippet=s[s.index('        // Each four-bit'):s.index('        const size_t last=w;')]
Path('mask_test.cpp').write_text('''#include <arm_neon.h>
#include <algorithm>
#include <cassert>
#include <random>
#include <cstdio>
#include <vector>
size_t compress(const int* from, int* to, int count,int threshold) {
    size_t w=0,k=0;
'''+snippet+'''
    return w;
}
int main(){
    std::mt19937 rng(101);
    int trials=0;
    for(int mask=0;mask<16;++mask) for (int n=0;n<=64;++n) for(int rep=0;rep<32;++rep){
        std::vector<int> from(n),to(n+1,-1),ref;
        int limit=1+(rng()%2046);
        int threshold=(limit<<20)|0xfffff;
        for(int j=0;j<n;++j) {
            const int code=(j<4 ? limit+((mask&(1<<j))==0) : int(rng()%2048));
            from[j]=(code<<20) | (int(rng())&0xfffff);
            if(code<=limit) ref.push_back(from[j]&0xfffff);
        }
        const auto w=compress(from.data(),to.data(),n,threshold);
        assert(w==ref.size() && std::equal(ref.begin(),ref.end(),to.begin()) && to[n]==-1);
        ++trials;
    }
    printf("masks,lengths,repeats,cases,failures\\n16,65,32,%d,0\\n",trials);
}
''')
run(['clang++','-O3','-std=c++17','mask_test.cpp','-o','mask_test'],check=True)
with open('archive/masks.csv','w') as f:run(['./mask_test'],stdout=f,check=True)
