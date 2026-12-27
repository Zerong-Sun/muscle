// Read valid lists after the force call. Do not change the device computation.
{
    static int last = -1, frame=0;
    int step=context.getStepCount();
    unsigned nt=pinnedCountMemory[0];
    if (nt<=interactingTiles.getSize() && (getenv("REPLAY") || (step%31==0 && step!=last))) {
        last=step;
        vector<mm_float4> pos;
        vector<mm_int2> exc;
        vector<unsigned> mask;
        vector<int> t;
        vector<cl_ushort> ids;
        int fresh=0;
        context.getPosq().download(pos);
        exclusionTiles.download(exc);
        exclusions.download(mask);
        interactingTiles.download(t);
        interactingAtoms.download(ids);
        rebuildNeighborList.download(&fresh);
        if (getenv("TIER")) {
            vector<cl_uint> counts;
            interactionCount.download(counts);
            if (counts[1]>1 || (fresh && counts[1])) throw OpenMMException("Invalid tier");
            if (counts[1]) for (unsigned k=0;k<nt;k++) t[k]|=1024;
        }
        auto size=context.getPeriodicBoxSize();
        unsigned n=context.getNumAtoms(), count=exc.size();
        if (n!=8867 || count!=468 || !getenv("NARROW")) throw OpenMMException("unexpected list format");
        ofstream out(string(getenv("DUMP"))+"/"+to_string(frame++)+".bin",ios::binary);
        out.write((char*)&step,4);
        out.write((char*)&fresh,4);
        out.write((char*)&nt,4);
        out.write((char*)&size,12);
        out.write((char*)pos.data(),n*16);
        out.write((char*)exc.data(),count*8);
        out.write((char*)mask.data(),count*128);
        out.write((char*)t.data(),nt*4);
        out.write((char*)ids.data(),nt*64);
        if (getenv("DUMP_VELOCITY") && fresh) {
            vector<mm_float4> vel;
            context.getVelm().download(vel);
            ofstream vout(string(getenv("DUMP"))+"/"+to_string(frame-1)+".vel",ios::binary);
            vout.write((char*)vel.data(),n*16);
            if (!vout) throw OpenMMException("velocity dump failed");
        }
        if(!out) throw OpenMMException("dump failed");
    }
}
