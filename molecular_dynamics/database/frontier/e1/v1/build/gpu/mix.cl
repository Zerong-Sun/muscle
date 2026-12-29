// Packed complex forward transform Z=A+iB for two real lattices.
// V_a+iV_b=(D+Im(H))*Z + i*Re(H)*conj(Z(-k)).
// One thread owns both members of each mirror pair, including Nyquist modes.
KERNEL void bccMix(GLOBAL real2* grid, GLOBAL const real4* coeff,
                   GLOBAL mixed* energy, int wantEnergy) {
    float sum=0;
    for (int j=GLOBAL_ID; j<(NX/2+1)*NY*NZ; j+=GLOBAL_SIZE) {
        real4 g=coeff[j];
        int k=as_int(g.w);
        if (j>k) continue;
        real2 a=grid[j], b=grid[k];
        real2 va=fma((real2)(g.z),b.yx,g.x*a);
        real2 vb=fma((real2)(g.z),a.yx,g.y*b);
        grid[j]=va;
        if (j!=k) grid[k]=vb;
        if (wantEnergy) sum+=dot(a,va)+(j==k ? 0.0f : dot(b,vb));
    }
    if (wantEnergy) energy[GLOBAL_ID]+=0.5f*sum;
}
