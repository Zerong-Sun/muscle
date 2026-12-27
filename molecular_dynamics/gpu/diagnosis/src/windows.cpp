#include "windows.h"
int main(){
    cout<<"seed,start,steps,tiles,max_displacement_nm,step_hits_sum,step_used_sum,step_ordered_sum,union_hits,union_used,union_ordered,bound_hits,bound_used,bound_ordered\n";
    for(int seed:{101,202}){
        Graph joined,bound;
        vector<int> X;
        vector<uint16_t> Y;
        vector<Point> start;
        int first=-1;
        double move2=0;
        Score sum;
        for(int f=0;f<=128;f++){
            ifstream in("diagnosis/windows_"+to_string(seed)+"/"+to_string(f)+".bin",ios::binary);
            auto h=readn<int>(in,3);
            auto L=readn<float>(in,3);
            auto x=readn<Point>(in,8867);
            in.seekg(468*(8+128),ios::cur);
            int nt=h[2];
            auto t=readn<int>(in,nt);
            auto y=readn<uint16_t>(in,nt*32);
            int step=h[0];
            assert(step==max(0,f-1));
            if(f==1){assert(!h[1] && x==start && X==t && Y==y);continue;}
            if(h[1]){
                if(first>=0){
                    auto u=score(joined),b=score(bound);
                    cout<<seed<<','<<first<<','<<step-first<<','<<X.size()<<','<<sqrt(move2);
                    for(auto p:{sum,u,b})cout<<','<<p.hits<<','<<p.used<<','<<p.ordered;
                    cout<<endl;
                }
                first=step;X=t;Y=y;start=x;move2=0;sum={};
                joined.assign(nt,{});bound.assign(nt,{});
            }
            assert(first>=0 && X==t && Y==y);
            for(int i=0;i<8867;i++)move2=max(move2,d2(x[i],start[i],L));
            assert(move2<=0.07*0.07);
            Graph now(nt);
            for(int k=0;k<nt;k++)for(int j=0;j<32;j++){
                int b=y[k*32+j];
                if(b==8867)continue;
                for(int i=0;i<32 && 32*t[k]+i<8867;i++){
                    double d=d2(x[32*t[k]+i],x[b],L);
                    int r=(j+32-i)%32;
                    if(h[1] && d<=1.14*1.14)bound[k][r]|=1u<<i;
                    if(d<1.){
                        now[k][r]|=1u<<i;joined[k][r]|=1u<<i;
                        assert(bound[k][r]&(1u<<i));
                    }
                }
            }
            auto p=score(now);
            sum.hits+=p.hits;sum.used+=p.used;sum.ordered+=p.ordered;
        } // omit incomplete final interval
    }
}
