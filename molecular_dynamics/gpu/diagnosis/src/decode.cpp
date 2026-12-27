// Compare raw V3 and lossless split-delta event streams on the same OpenCL device.
#define CL_SILENCE_DEPRECATION
#include <OpenCL/opencl.h>
#include <mach/mach_time.h>
#include <stdexcept>
#define DELTAS_LIBRARY
#include "deltas.cpp"

void ok(cl_int rc){
    if(rc!=CL_SUCCESS)throw runtime_error("OpenCL error "+to_string(rc));
}
int main(int argc,char** argv){
    assert(argc==4);
    ofstream timing(argv[3]);
    assert(timing);
    timing<<"bits,round,stage,bins,slots,payload_B,ticks,us\n";
    auto h=readn<int>(cin,4);
    assert(h[0]==101 && h[1]==6 && h[2]==7);
    auto box=readn<float>(cin,3);
    auto X=readn<int>(cin,h[3]);
    auto Y=readn<uint16_t>(cin,h[3]*32);
    auto v=readn<Point>(cin,N);
    auto bases=canonical(X,Y);
    Levels w;
    w.build(box,readn<Point>(cin,N),v,X,Y,true);
    vector<Frame> frames={w.start};
    for(int i=1;i<h[2];i++)frames.push_back(readn<Point>(cin,N));
    mach_timebase_info_data_t scale;
    mach_timebase_info(&scale);
    cl_int rc;
    cl_device_id dev;
    ok(clGetDeviceIDs(nullptr,CL_DEVICE_TYPE_GPU,1,&dev,nullptr));
    char name[128];
    ok(clGetDeviceInfo(dev,CL_DEVICE_NAME,sizeof(name),name,nullptr));
    assert(string(name)=="Apple M2 Pro");
    auto ctx=clCreateContext(nullptr,1,&dev,nullptr,nullptr,&rc);ok(rc);
    auto queue=clCreateCommandQueue(ctx,dev,CL_QUEUE_PROFILING_ENABLE,&rc);ok(rc);
    ifstream file(argv[1]);
    string code((istreambuf_iterator<char>(file)),{});
    ifstream encoder(argv[2]);
    code+="\n"+string((istreambuf_iterator<char>(encoder)),{});
    const char* source=code.c_str();
    auto prog=clCreateProgramWithSource(ctx,1,&source,nullptr,&rc);ok(rc);
    rc=clBuildProgram(prog,1,&dev,"-cl-std=CL1.2",nullptr,nullptr);
    if(rc){
        char log[8192]={};
        clGetProgramBuildInfo(prog,dev,CL_PROGRAM_BUILD_LOG,sizeof log,log,nullptr);
        cerr<<log<<endl;ok(rc);
    }
    cout<<"bits,round,order,method,step,visits,active,different_words,ticks,us\n";
    for(int bits:{2,4}){
        Levels::Events ref;
        ref.build(w.edges,w.tiles,bits);
        auto packed=encode(w,ref,bits,1,bases);
        vector<Graph> expected{ref.active};
        vector<unsigned char> peaks(N);
        vector<long> reads;
        for(auto& f:frames){
            long before=ref.visits;
            for(int a=0;a<N;a++){
                auto d=diff(f[a],w.start[a],box);
                assert(dot(d,d)<=.07*.07);
                auto u=sub(d,w.limit[a].shift);
                ref.update(a,w.level(sqrt(dot(u,u))/w.limit[a].radius,bits));
            }
            peaks.insert(peaks.end(),ref.current.begin(),ref.current.end());
            reads.push_back(ref.visits-before);
            expected.push_back(ref.active);
        }
        vector<cl_mem> memory;
        auto buf=[&](auto& v){
            auto obj=clCreateBuffer(ctx,CL_MEM_READ_WRITE|CL_MEM_COPY_HOST_PTR,
                                    v.size()*sizeof(v[0]),v.data(),&rc);
            ok(rc);memory.push_back(obj);return obj;
        };
        auto arg=[](cl_kernel k,int i,auto v){ok(clSetKernelArg(k,i,sizeof(v),&v));};
        // Time materialization of the compressed byte stream separately from
        // geometric construction and initial bucketing. Use the actual device
        // output for the subsequent activation benchmark.
        vector<unsigned> starts{0},keys;
        auto grouped=makeBins(w,ref,bits,1,bases);
        for(auto& row:grouped){
            assert(is_sorted(row.begin(),row.end()));
            keys.insert(keys.end(),row.begin(),row.end());
            starts.push_back(keys.size());
        }
        unsigned bins=starts.size()-1,groups=(bins+127)/128;
        vector<unsigned> offsets(bins+1),sums(groups);
        // Worst case: a 2-byte header, one mask byte and 7 nibbles per key.
        vector<uint8_t> payload(7*keys.size());
        auto off=buf(offsets),packedIds=buf(payload),indices=buf(keys);
        auto startBuf=buf(starts),sumBuf=buf(sums);
        cl_kernel build[3];
        const char* labels[]={"lengths","groupOffsets","emitCodes"};
        for(int j=0;j<3;j++){
            auto k=clCreateKernel(prog,labels[j],&rc);ok(rc);
            build[j]=k;
            if(j==1){
                arg(k,0,sumBuf);arg(k,1,groups);arg(k,2,off);arg(k,3,bins);
            }else{
                arg(k,0,startBuf);arg(k,1,indices);arg(k,2,off);arg(k,3,sumBuf);arg(k,4,bins);
                if(j==2)arg(k,5,packedIds);
            }
        }
        size_t threads=128,work=groups*threads;
        for(int r=-1;r<8;r++){
            cl_event evt[3];
            for(int j=0;j<3;j++)
                ok(clEnqueueNDRangeKernel(queue,build[j],1,nullptr,j==1?&threads:&work,&threads,0,nullptr,evt+j));
            ok(clFinish(queue));
            for(int j=0;j<3;j++){
                cl_ulong a,b;
                ok(clGetEventProfilingInfo(evt[j],CL_PROFILING_COMMAND_START,8,&a,nullptr));
                ok(clGetEventProfilingInfo(evt[j],CL_PROFILING_COMMAND_END,8,&b,nullptr));
                ok(clReleaseEvent(evt[j]));
                timing<<bits<<','<<r<<','<<labels[j]<<','<<bins<<','<<keys.size()<<','
                      <<packed.data.size()<<','<<b-a<<','<<double(b-a)*scale.numer/scale.denom/1000<<'\n';
            }
            if(r<0 || r==7){
                ok(clEnqueueReadBuffer(queue,off,CL_TRUE,0,4*offsets.size(),offsets.data(),0,nullptr,nullptr));
                assert(offsets==packed.base);
                ok(clEnqueueReadBuffer(queue,packedIds,CL_TRUE,0,packed.data.size(),payload.data(),0,nullptr,nullptr));
                assert(equal(packed.data.begin(),packed.data.end(),payload.begin()));
            }
        }
        for(auto k:build)ok(clReleaseKernel(k));
        auto input=buf(peaks),output=buf(expected[0]);
        const size_t bytes=w.tiles*128;
        cl_kernel kernels[2];
        for(int i=0;i<2;i++){
            auto k=clCreateKernel(prog,i?"coded":"raw",&rc);ok(rc);
            kernels[i]=k;
            arg(k,0,input);arg(k,1,i?off:buf(ref.offsets));
            arg(k,2,i?packedIds:buf(ref.slots));arg(k,3,output);arg(k,5,ref.width);
            if(i)arg(k,6,buf(bases));
        }
        size_t local=128,global=((N+127)/128)*128;
        for(int round=-1;round<8;round++)for(int order=0;order<2;order++){
            int mode=(round+order+2)%2;
            auto k=kernels[mode];
            ok(clEnqueueWriteBuffer(queue,output,CL_TRUE,0,bytes,expected[0].data(),0,nullptr,nullptr));
            vector<cl_event> events(frames.size());
            vector<Graph> obtained(frames.size(),Graph(w.tiles));
            // Queue the whole window. Read back every step only during warm-up.
            for(int t=0;t<int(frames.size());t++){
                arg(k,4,t);
                ok(clEnqueueNDRangeKernel(queue,k,1,nullptr,&global,&local,0,nullptr,&events[t]));
                if(round<0 || t==h[2]-1)
                    ok(clEnqueueReadBuffer(queue,output,CL_FALSE,0,bytes,obtained[t].data(),0,nullptr,nullptr));
            }
            ok(clFinish(queue));
            for(int t=0;t<h[2];t++){
                long wrong=-1;
                if(round<0 || t==h[2]-1){
                    wrong=0;
                    for(int i=0;i<w.tiles;i++)for(int j=0;j<32;j++)wrong+=obtained[t][i][j]!=expected[t+1][i][j];
                    assert(wrong==0);
                }
                cl_ulong start,end;
                ok(clGetEventProfilingInfo(events[t],CL_PROFILING_COMMAND_START,8,&start,nullptr));
                ok(clGetEventProfilingInfo(events[t],CL_PROFILING_COMMAND_END,8,&end,nullptr));
                ok(clReleaseEvent(events[t]));
                long count=0;
                for(auto& tile:expected[t+1])for(unsigned w:tile)count+=__builtin_popcount(w);
                cout<<bits<<','<<round<<','<<order<<','<<(mode?"coded":"raw")<<','<<t+h[1]<<','
                    <<reads[t]<<','<<count<<','<<wrong<<','<<end-start<<','
                    <<double(end-start)*scale.numer/scale.denom/1000<<'\n';
            }
        }
        for(auto k:kernels)ok(clReleaseKernel(k));
        for(auto b:memory)ok(clReleaseMemObject(b));
    }
    ok(clReleaseProgram(prog));ok(clReleaseCommandQueue(queue));ok(clReleaseContext(ctx));
}
