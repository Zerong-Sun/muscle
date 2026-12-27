#include <cmath>
#include <cstdint>
#include <algorithm>
// Independent all-pairs double-precision, fixed orthorhombic minimum image.
// Comparisons use strict r<1 nm. Exclusions are removed after geometric enumeration.
extern "C" void truth(int n,const double* x,const double* box,const int* ex,int num,uint64_t* out){
    std::fill_n(out,(n*n+63)/64,0ull);
    const double a=box[0],b=box[1],c=box[2];
    for(int i=0;i<n;i++){
        for(int j=i+1;j<n;j++){
            double dx=x[3*i]-x[3*j];
            dx-=std::nearbyint(dx/a)*a;
            double dy=x[3*i+1]-x[3*j+1];
            dy-=std::nearbyint(dy/b)*b;
            double dz=x[3*i+2]-x[3*j+2];
            dz-=std::nearbyint(dz/c)*c;
            if(dx*dx+dy*dy+dz*dz<1.0){
                int p=i*n+j;
                out[p/64]|=1ull<<(p%64);
            }
        }
    }
    for(int k=0;k<num;k++){
        int i=ex[k*2],j=ex[k*2+1];
        int p=std::min(i,j)*n+std::max(i,j);
        out[p/64]&=~(1ull<<(p%64));
    }
}
