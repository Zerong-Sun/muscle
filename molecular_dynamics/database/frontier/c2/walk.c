/* No RNG here. The caller supplies independent, indexable Philox streams. */
#include <math.h>
#include <stdint.h>
#define N 96
#define S 18

static int draw(const double *cdf, double u) {
    int k = 0;
    while (k < 6 && u >= cdf[k]) ++k;
    return k;
}

/* Each input weight occupies an interval of length w_i. One common phase
   per occupied bin picks a parent at each lattice point. Output order is
   deterministic given the phase and independent of later motion noise. */
static int resample(const int *pos, const double *w, const uint8_t *bins,
                    const double *priority, const double *u, int *parent,
                    double *neww, double *audit) {
    int start[S], end[S], next[N], count[S], occupied = 0;
    double mass[S] = {0}, score[S], fraction[S], scale = 0;
    for (int j=0;j<S;j++) start[j] = -1;
    for (int i=0;i<N;i++) {
        int j=bins[pos[i]];
        if (start[j]<0) { start[j]=i; occupied++; }
        else next[end[j]]=i;
        next[i]=-1;
        end[j]=i;
        mass[j]+=w[i];
    }
    for (int j=0;j<S;j++) {
        score[j] = start[j]<0 ? 0 : (priority[j]<0 ? 1 : priority[j]*mass[j]);
        scale+=score[j];
    }
    if (!(scale>0) || !isfinite(scale)) return 1;
    int left=N;
    for (int j=0;j<S;j++) {
        double n=(N-occupied)*score[j]/scale;
        count[j]=start[j]<0 ? 0 : 1+(int)n;
        left-=count[j];
        fraction[j]=start[j]<0 ? -2 : n-(int)n;
    }
    while (left-->0) {
        int j=0;
        for (int k=1;k<S;k++) if (fraction[k]>fraction[j]) j=k;
        if (fraction[j]<0) return 2;
        ++count[j]; fraction[j]=-1;
    }
    int c=0;
    double total=0, realized=0;
    for (int j=0;j<S;j++) if (count[j]>0) {
        int i=start[j];
        double step=mass[j]/count[j], upper=w[i], check=0;
        if (!(step>0) || !isfinite(step)) return 3;
        for (int k=i;k>=0;k=next[k]) {
            double expected=step*count[j]*(w[k]/mass[j]);
            audit[0]=fmax(audit[0],fabs(expected-w[k]));
            realized-=w[k]*pos[k]/17.;
        }
        for (int k=0;k<count[j];k++) {
            double cut=(u[j]+k)*step;
            while (cut>=upper && next[i]>=0) { i=next[i]; upper+=w[i]; }
            if (c>=N) return 4;
            neww[c]=step; parent[c++]=i;
            check+=step;
            realized+=step*pos[i]/17.;
        }
        total+=check;
        audit[1]=fmax(audit[1],fabs(check-mass[j]));
    }
    audit[2]=fmax(audit[2],fabs(total-1));
    audit[3]+=realized;
    return c!=N || audit[2]>1.e-10 || audit[1]>1.e-10 || audit[0]>1.e-10 ? 5 : 0;
}

int walk(int direct,int warm,int nblock,int trace,
         const double *trans,const double *alpha,const uint8_t *bins,
         const double *priority,const double *init,const double *noise,
         const double *inject,const double *phases,double *curve,
         double *family,double *audit,uint8_t *records,double *weights) {
    int state[N], root[N], parent[N], pos[N], oldroot[N];
    double w[N], neww[N];
    for (int i=0;i<N;i++) {
        state[i]=draw(alpha,init[i]); root[i]=i; w[i]=1./N;
        parent[i]=i; neww[i]=1./N;
    }
    for (int t=0;t<nblock;t++) {
        const double *move=noise+t*4*N;
        int store=trace==2 || (trace==1 && (t<16 || t>=nblock-16));
        for (int i=0;i<N;i++) {
            int x=state[i], hit=0;
            for (int k=0;k<4;k++) {
                double r=move[k*N+i];
                x+= (r>=trans[2*x+1]) - (r<trans[2*x]);
                if (x==S) {
                    hit=1;
                    curve[t]+=w[i];
                    if (t>=warm) family[root[i]]+=w[i];
                    x=draw(alpha,inject[t*N+i]); /* max one hit within 4 ticks */
                }
            }
            pos[i]=x; oldroot[i]=root[i];
            if (store) {
                uint8_t *a=records+6*(t*N+i);
                a[0]=state[i]; a[1]=x; a[2]=root[i]; a[3]=hit;
                weights[2*(t*N+i)]=w[i];
            }
        }
        if (!direct) {
            int status=resample(pos,w,bins,priority,phases+t*S,parent,neww,audit);
            if (status!=0) return status;
        }
        for (int i=0;i<N;i++) {
            int p=parent[i];
            state[i]=pos[p]; root[i]=oldroot[p]; w[i]=neww[i];
            if (store) {
                uint8_t *a=records+6*(t*N+i);
                a[4]=p; a[5]=state[i];
                weights[2*(t*N+i)+1]=w[i];
            }
        }
    }
    for (int i=0;i<N;i++) audit[4+root[i]]+=w[i];
    return 0;
}

/* Small probe used to test selection, including elimination and splitting. */
int probe(const double *w,const double *u,double *out) {
    int pos[N], p[N];
    uint8_t bins[S]={0};
    double priority[S]={-1}, audit[4]={0}, nw[N];
    for (int i=0;i<N;i++) pos[i]=i%S;
    int code=resample(pos,w,bins,priority,u,p,nw,audit);
    if (code==0) for (int i=0;i<N;i++) out[p[i]]+=nw[i];
    return code;
}
