// Each row represents one candidate. Evaluate both direct r and reconstructed r.
__kernel void sample(__global const float* params, __global const float* distance,
                     __global float2* result) {
    uint i=get_global_id(0), k=get_global_id(1), n=get_global_size(0);
    __global const float* c=params+24*k;
    float x=distance[i%(n/2)];
    float r2=x*x;
    float r=i<n/2 ? x : r2*native_rsqrt(r2);
    float el=fma(-c[0],r,fma(-c[1],r2,c[2]));
    float eq=fma(-c[1],r2,fma(-c[0],r,c[2]));
    float g=native_exp2(c[3]==0.0f ? el : eq);
    float p=fma(fma(fma(fma(c[11],r2,c[9]),r2,c[7]),r2,c[5]),r,
                fma(fma(fma(c[10],r2,c[8]),r2,c[6]),r2,c[4]));
    float q=fma(fma(fma(fma(fma(c[21],r2,c[19]),r2,c[17]),r2,c[15]),r2,c[13]),r,
                fma(fma(fma(fma(fma(c[22],r2,c[20]),r2,c[18]),r2,c[16]),r2,c[14]),r2,c[12]));
    result[k*n+i]=(float2)(g*q,g*p);
}
