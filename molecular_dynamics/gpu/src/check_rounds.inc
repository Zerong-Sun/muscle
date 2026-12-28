// Independent device-list audit. No timing runs use this plugin.
if (getenv("AUDIT_ROUNDS") && getenv("ROUND_MASK")) {
    static int call=0;
    const unsigned nt=pinnedCountMemory[0];
    if (nt<=interactingTiles.getSize() && call<129) {
        vector<mm_int2> headers;
        vector<mm_float4> p, centers;
        vector<cl_ushort> ids;
        int rebuild;
        rebuildNeighborList.download(&rebuild);
        interactingTiles.download(headers);
        interactingAtoms.download(ids);
        context.getPosq().download(p);
        oldPositions.download(centers);
        const int n=context.getNumAtoms();
        auto box=context.getPeriodicBoxSize();
        auto sq=[](double x,double period) { x-=__builtin_nearbyint(x/period)*period; return x*x; };
        auto d2=[&](const mm_float4& a,const mm_float4& b) {
            return sq(double(a.x)-b.x,box.x)+sq(double(a.y)-b.y,box.y)+sq(double(a.z)-b.z,box.z);
        };
        unsigned far=0,busy=0,farBusy=0,possible=0,unsafe=0,unguarded=0,escaped=0,allHits=0,shortHits=0,mixedFar=0;
        for (int i=0;i<n;i++) {
            double r=centers[i].w+2e-6;
            escaped+=d2(centers[i],p[i])>r*r;
        }
        for (unsigned k=0; k<nt; ++k) {
            unsigned nearMask=0, hitMask=0, danger=0, flags=(unsigned)headers[k].y;
            int start=32*headers[k].x;
            if (start<0 || start>=n) throw OpenMMException("Invalid round header");
            for (int j=0;j<32;j++) {
                int b=ids[32*k+j];
                if (b==n) continue;
                if (b>n) throw OpenMMException("Invalid column");
                for (int i=0;i<32 && start+i<n;i++) {
                    unsigned bit=1u<<((j+32-i)&31);
                    int a=start+i;
                    // Check against the mathematical bound, allowing the
                    // builder extra margin for single-precision rounding.
                    if (flags&bit) {
                        double limit=0.5+double(centers[a].w)+centers[b].w;
                        if (d2(centers[a],centers[b])<=limit*limit) danger|=bit;
                    }
                    double s=d2(p[a],p[b]);
                    if (s>=1.) continue;
                    ++allHits;
                    hitMask|=bit;
                    if (s<0.25) nearMask|=bit;
                    else if (!(flags&bit)) ++mixedFar;
                    if (flags&bit) ++shortHits;
                }
            }
            far+=__builtin_popcount(flags);
            busy+=__builtin_popcount(hitMask);
            farBusy+=__builtin_popcount(hitMask&flags);
            possible+=__builtin_popcount(hitMask&~nearMask);
            unsafe+=__builtin_popcount(nearMask&flags);
            unguarded+=__builtin_popcount(danger);
        }
        fprintf(stderr,"ROUNDS,%d,%d,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%d\n",call++,rebuild,nt,
                far,busy,farBusy,possible,unsafe,unguarded,escaped,allHits,shortHits,mixedFar,(int)context.getStepCount());
    }
}
// In the two-charge control, recover the bit for the exact same pair
// through compaction and any device reordering. No production instrumentation.
if (getenv("TRACE_PAIR") && getenv("ROUND_MASK") && pinnedCountMemory[0]<=interactingTiles.getSize()) {
    vector<mm_int2> headers;
    vector<cl_ushort> ids;
    vector<mm_float4> pos;
    int rebuild, a=-1, b=-1;
    rebuildNeighborList.download(&rebuild);
    interactingTiles.download(headers);
    interactingAtoms.download(ids);
    context.getPosq().download(pos);
    const auto& index=context.getAtomIndex();
    for (int i=0; i<context.getNumAtoms(); ++i) {
        if (index[i]==0) a=i;
        if (index[i]==512) b=i;
    }
    if (a<0 || b<0) throw OpenMMException("Invalid atom mapping");
    for (unsigned k=0; k<pinnedCountMemory[0]; ++k) {
        for (int row : {a,b}) {
            if (headers[k].x!=row/32) continue;
            for (int j=0;j<32;++j) {
                if (ids[32*k+j]!=a+b-row) continue;
                unsigned r=(j+32-row%32)&31;
                fprintf(stderr,"PAIR,%.12f,%d,%u,%u\n",pos[b].x-pos[a].x,rebuild,r,
                        ((unsigned)headers[k].y>>r)&1u);
            }
        }
    }
}
