
/* Compiled after the frozen walk.c with N set to the follow-up budget. */
int single(int stratified,int warm,int ticks,const double *trans,
           const double *alpha,const uint8_t *bins,const double *priority,
           const double *init,const double *noise,const double *inject,
           const double *phases,double *curve,double *family,double *audit) {
    int state[N], root[N], parent[N], pos[N], oldroot[N];
    double w[N],neww[N];
    for (int i=0;i<N;i++) {
        state[i]=draw(alpha,init[i]); root[i]=i; w[i]=1./N;
    }
    for (int t=0;t<ticks;t++) {
        int n[S]={0}, rank[S]={0}, nl[S]={0}, nr[S]={0};
        if (stratified) for (int i=0;i<N;i++) n[state[i]]++;
        for (int i=0;i<N;i++) {
            int x=state[i];
            double u;
            if (stratified) {
                u=noise[t*S+x]+(double)rank[x]++/n[x];
                if (u>=1) u-=1;
            } else u=noise[t*N+i];
            int left=u<trans[2*x], right=u>=trans[2*x+1];
            nl[x]+=left;
            nr[x]+=right;
            x+=right-left;
            if (x==S) {
                curve[t]+=w[i];
                if (t>=warm) family[root[i]]+=w[i];
                x=draw(alpha,inject[t*N+i]);
            }
            pos[i]=x; oldroot[i]=root[i];
        }
        if (stratified) for (int x=0;x<S;x++) {
            double el=nl[x]-n[x]*trans[2*x];
            double er=nr[x]-n[x]*(1-trans[2*x+1]);
            double err=fmax(fabs(el+er),fmax(fabs(el),fabs(er)));
            audit[N+4]=fmax(audit[N+4],err);
            if (err>1.0000000001) return 6;
        }
        int status=resample(pos,w,bins,priority,phases+t*S,parent,neww,audit);
        if (status) return status;
        for (int i=0;i<N;i++) {
            state[i]=pos[parent[i]]; root[i]=oldroot[parent[i]]; w[i]=neww[i];
        }
    }
    for (int i=0;i<N;i++) audit[4+root[i]]+=w[i];
    return 0;
}
