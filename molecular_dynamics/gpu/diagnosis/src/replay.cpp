// Apple OpenCL 1.2. Reuse exactly the host packing and quantization code.
#define CL_SILENCE_DEPRECATION
#include <OpenCL/opencl.h>
#include <stdexcept>
#include "prediction.h"

void ok(cl_int rc){
    if(rc!=CL_SUCCESS)throw runtime_error("OpenCL status "+to_string(rc));
}
int main(int argc,char** argv){
    assert(argc==2);
    auto h=readn<int>(cin,4);
    assert(h[0]==101 && h[1]==6 && h[2]==7 && h[3]==9052);
    Window w;
    w.L=readn<float>(cin,3);
    w.X=readn<int>(cin,h[3]);
    w.Y=readn<uint16_t>(cin,h[3]*32);
    w.velocity=readn<Point>(cin,N);
    w.start=readn<Point>(cin,N);
    w.build();
    vector<cl_ushort> ids;
    for(auto& t:w.plans[tight])for(int b:t.y)ids.push_back(b);
    size_t n=ids.size(),tileCount=n/32,padded=32*((N+31)/32);
    Point box={w.L[0],w.L[1],w.L[2],0};
    cl_int rc;
    cl_device_id dev;
    ok(clGetDeviceIDs(nullptr,CL_DEVICE_TYPE_GPU,1,&dev,nullptr));
    cl_context ctx=clCreateContext(nullptr,1,&dev,nullptr,nullptr,&rc);ok(rc);
    auto queue=clCreateCommandQueue(ctx,dev,0,&rc);ok(rc);
    ifstream file(argv[1]);
    string code((istreambuf_iterator<char>(file)),{});
    const char* source=code.c_str();
    auto program=clCreateProgramWithSource(ctx,1,&source,nullptr,&rc);ok(rc);
    rc=clBuildProgram(program,1,&dev,"-cl-std=CL1.2",nullptr,nullptr);
    if(rc){
        char log[8192]={};
        clGetProgramBuildInfo(program,dev,CL_PROGRAM_BUILD_LOG,sizeof log,log,nullptr);
        cerr<<log<<endl;ok(rc);
    }
    auto level=clCreateKernel(program,"levels",&rc);ok(rc);
    auto check=clCreateKernel(program,"check",&rc);ok(rc);
    vector<cl_mem> memory;
    auto buffer=[&](size_t bytes,void* data=nullptr){
        auto b=clCreateBuffer(ctx,CL_MEM_READ_WRITE|(data?CL_MEM_COPY_HOST_PTR:0),bytes,data,&rc);
        ok(rc);memory.push_back(b);return b;
    };
    auto arg=[](cl_kernel k,int i,auto value){ok(clSetKernelArg(k,i,sizeof value,&value));};
    auto fetch=[&](cl_mem b,auto& a){
        ok(clEnqueueReadBuffer(queue,b,CL_TRUE,0,sizeof(a[0])*a.size(),a.data(),0,nullptr,nullptr));
    };
    arg(level,0,buffer(N*sizeof(Point),w.start.data()));
    auto current=buffer(padded*sizeof(Point)),bins=buffer(padded);
    arg(level,1,current);arg(level,2,buffer(N*sizeof(Point),w.velocity.data()));
    arg(level,3,box);arg(level,4,bins);
    arg(check,0,current);arg(check,1,buffer(tileCount*4,w.levels.words.data()));
    arg(check,2,buffer(n*2,ids.data()));arg(check,3,bins);arg(check,4,box);
    auto hits=buffer(n*4),masks=buffer(tileCount*4);
    arg(check,6,hits);arg(check,7,masks);
    size_t lanes=32;
    cout<<"seed,step,tiles,active_rounds,empty_tiles,hits,different_columns,float_only,double_only,max_boundary_distance_nm\n";
    for(int age=0;age<h[2];age++){
        Frame x=age?readn<Point>(cin,N):w.start;
        x.resize(padded);
        ok(clEnqueueWriteBuffer(queue,current,CL_TRUE,0,padded*sizeof(Point),x.data(),0,nullptr,nullptr));
        ok(clEnqueueNDRangeKernel(queue,level,1,nullptr,&padded,&lanes,0,nullptr,nullptr));
        vector<unsigned char> levels(padded);
        fetch(bins,levels);
        if(*max_element(levels.begin(),levels.end())>30)throw runtime_error("outer list expired");
        vector<unsigned> full(n),pruned(n),words(tileCount);
        for(int all:{1,0}){
            arg(check,5,all);
            ok(clEnqueueNDRangeKernel(queue,check,1,nullptr,&n,&lanes,0,nullptr,nullptr));
            fetch(hits,all?full:pruned);
        }
        fetch(masks,words);
        long rounds=0,empty=0,pairs=0,different=0;
        for(auto m:words){rounds+=8*__builtin_popcount(m);empty+=!m;}
        long floatOnly=0,doubleOnly=0;
        double edge=0;
        for(size_t j=0;j<n;j++){
            different+=full[j]!=pruned[j];
            pairs+=__builtin_popcount(full[j]);
            if(ids[j]==N)continue;
            int base=32*w.plans[tight][j/32].x;
            for(int i=0;i<32 && base+i<N;i++){
                double distance2=d2(x[base+i],x[ids[j]],w.L);
                bool device=full[j]&(1u<<i);
                if(device!=(distance2<1)){
                    floatOnly+=device;
                    doubleOnly+=!device;
                    edge=max(edge,abs(sqrt(distance2)-1));
                }
            }
        }
        assert(!different);
        cout<<h[0]<<','<<h[1]+age<<','<<tileCount<<','<<rounds<<','<<empty<<','<<pairs<<','<<different
            <<','<<floatOnly<<','<<doubleOnly<<','<<edge<<endl;
    }
    for(auto b:memory)ok(clReleaseMemObject(b));
    ok(clReleaseKernel(check));ok(clReleaseKernel(level));ok(clReleaseProgram(program));
    ok(clReleaseCommandQueue(queue));ok(clReleaseContext(ctx));
}
