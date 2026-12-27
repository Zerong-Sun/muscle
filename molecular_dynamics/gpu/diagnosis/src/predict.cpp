#include "prediction.h"
int main(int argc,char** argv){
    tests();
    testRotations();
    cout<<"seed,start,step,model,tiles,hits,exceptions,flagged_tiles,unguarded_misses,misses,candidates,used,ordered,whole_tile_ordered,persistent_candidates,persistent_ordered,packed_rounds,expanded,blocks0,blocks8,blocks16,blocks24,blocks32,outer_rounds,adaptive_rounds,adaptive_skipped\n";
    if(argc>1){
        assert(argc==2 && string(argv[1])=="--sample");
        // One independently replayable window. Read the future only after build().
        auto h=readn<int>(cin,4);
        assert(h[0]==101 && h[1]==6 && h[2]==7 && h[3]==9052);
        Window w;
        w.L=readn<float>(cin,3);
        w.X=readn<int>(cin,h[3]);
        w.Y=readn<uint16_t>(cin,h[3]*32);
        w.velocity=readn<Point>(cin,N);
        w.start=readn<Point>(cin,N);
        w.build();
        w.evaluate(h[0],h[1],h[1],w.start);
        for(int age=1;age<h[2];age++)
            w.evaluate(h[0],h[1],h[1]+age,readn<Point>(cin,N));
        assert(cin.peek()==EOF);
        return 0;
    }
    for(int seed:{101,202}){
        string dir="diagnosis/windows_"+to_string(seed)+"/";
        Window w;
        int first=-1;
        vector<Frame> frames;
        for(int f=0;f<=128;f++){
            if(f==1)continue;
            ifstream in(dir+to_string(f)+".bin",ios::binary);
            auto h=readn<int>(in,3);
            auto L=readn<float>(in,3);
            auto x=readn<Point>(in,N);
            in.seekg(468*(8+128),ios::cur);
            auto X=readn<int>(in,h[2]);
            auto Y=readn<uint16_t>(in,32*h[2]);
            assert(h[0]==max(0,f-1));
            if(h[1]){
                // Emit only complete windows. Build never sees their length.
                for(int i=0;i<(int)frames.size();i++)w.evaluate(seed,first,first+i,frames[i]);
                frames.clear();
                first=h[0];
                ifstream v(dir+to_string(f)+".vel",ios::binary);
                w=Window{};
                w.L=L;w.X=X;w.Y=Y;w.start=x;w.velocity=readn<Point>(v,N);
                w.build();
            }
            assert(first>=0 && L==w.L && X==w.X && Y==w.Y);
            frames.push_back(x);
        }
    }
}
