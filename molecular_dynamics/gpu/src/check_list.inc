// Diagnostic build only. Cover ordinary and exception tiles, account for
// both diagonal orientations once and remove topology exclusions separately.
{
    static int iteration = -1;
    unsigned nt = pinnedCountMemory[0];
    if (nt<=interactingTiles.getSize() && (++iteration==0 || iteration==4 ||
             iteration==9 || iteration==30 || iteration==101 || iteration==250)) {
        const int n=context.getNumAtoms(),b=(n+31)/32;
        vector<mm_float4> x;
        vector<mm_int2> ex;
        vector<unsigned> mask;
        vector<int> t,ids;
        context.getPosq().download(x);
        exclusionTiles.download(ex);
        exclusions.download(mask);
        if (getenv("ROUND_MASK")) {
            vector<mm_int2> headers;
            interactingTiles.download(headers);
            for (int k=0; k<nt; ++k) {
                t.push_back(headers[k].x);
            }
        } else interactingTiles.download(t);
        if(getenv("NARROW")){
            vector<cl_ushort> shortIDs;
            interactingAtoms.download(shortIDs);
            ids.assign(shortIDs.begin(),shortIDs.end());
        } else interactingAtoms.download(ids);
        vector<unsigned char> cover(b*n,0);
        int sentinel=0,dup=0,miss=0,active=0,valid=0,invalid=0;
        vector<int> exmap(b*b,-1);
        for(int k=0;k<(int)ex.size();k++) exmap[ex[k].x*b+ex[k].y]=k;
        bool packed=getenv("HALVES")!=nullptr;
        bool tier=getenv("TIER")!=nullptr;
        vector<cl_uint> counts;
        if (tier) interactionCount.download(counts);
        for(int k=0;k<(int)nt;k++){
            bool paired=packed && (t[k]&512);
            bool off=tier && (t[k]&512) && !counts[1] && string(getenv("TIER"))!="full" && string(getenv("TIER")).find("all")==string::npos;
            if (packed || tier) t[k] &= ~512;
            if(t[k]<0 || t[k]>=b) throw OpenMMException("Invalid tile");
            for(int j=0;j<32;j++){
                int a=ids[32*k+j];
                if(a==n){sentinel++;continue;}
                if(a<0 || a>=n) throw OpenMMException("Invalid neighbor");
                auto& slot=cover[t[k]*n+a];
                if(slot) invalid++;
                if(off)continue;
                slot=paired ? (1u<<(j/16)) : 3u;
            }
        }
        mm_float4 size=context.getPeriodicBoxSize();
        auto sq=[](double d,double period){d-=__builtin_nearbyint(d/period)*period;return d*d;};
        for(int i=0;i<n;i++)for(int j=0;j<i;j++) {
            int k=exmap[(i/32)*b+(j/32)];
            double d2=sq(double(x[i].x)-x[j].x,size.x)+sq(double(x[i].y)-x[j].y,size.y)+sq(double(x[i].z)-x[j].z,size.z);
            if(d2>=1.0)continue;
            active++;
            if(k>=0 && !(mask[32*k+(i%32)] & (1u<<(j%32)))) continue;
            valid++;
            int count=(k>=0)+((cover[(i/32)*n+j]>>(i%32/16))&1)+((cover[(j/32)*n+i]>>(j%32/16))&1);
            if(count<1)miss++;
            if(count>1)dup++;
        }
        fprintf(stderr,"LIST,%d,%u,%zu,%d,%d,%d,%d,%d,%d\n",iteration,nt,ex.size(),sentinel,active,valid,miss,dup,invalid);
    }
}
