// Only in the instrumented build. Record OpenCL event times, including VkFFT.
#include <OpenCL/opencl.h>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include <mutex>
namespace measurement {
struct Entry {cl_event e; cl_command_queue q; std::string name; size_t g,b;};
struct Events {
    std::mutex m;
    std::vector<Entry> a;
    void dump(){
        for(auto &r:a){
            cl_ulong t=0,u=0;
            cl_int status=clWaitForEvents(1,&r.e);
            status |= clGetEventProfilingInfo(r.e,CL_PROFILING_COMMAND_START,8,&t,nullptr);
            status |= clGetEventProfilingInfo(r.e,CL_PROFILING_COMMAND_END,8,&u,nullptr);
            fprintf(stderr,"E,%s,%llu,%llu,%zu,%zu,%d,%p\n",r.name.c_str(),t,u,r.g,r.b,status,(void*)r.q);
            clReleaseEvent(r.e);
        }
        a.clear();
    }
    ~Events(){dump();}
};
inline Events& trace(){static Events t;return t;}
inline cl_command_queue queue(cl_context c,cl_device_id d,cl_command_queue_properties p,cl_int* e){
    return clCreateCommandQueue(c,d,p|CL_QUEUE_PROFILING_ENABLE,e);
}
inline cl_int launch(cl_command_queue q,cl_kernel k,cl_uint dim,const size_t* o,const size_t* g,const size_t* b,cl_uint n,const cl_event* w,cl_event* ev){
    cl_event e;
    auto status=clEnqueueNDRangeKernel(q,k,dim,o,g,b,n,w,&e);
    if(status!=CL_SUCCESS)return status;
    if(ev){*ev=e;clRetainEvent(e);}
    char name[256]={};
    clGetKernelInfo(k,CL_KERNEL_FUNCTION_NAME,sizeof(name),name,nullptr);
    size_t x=1,y=1;
    for(int i=0;i<dim;i++){ x*=g[i];y*=b?b[i]:0; }
    auto& t=trace();
    std::lock_guard<std::mutex> guard(t.m);
    t.a.push_back({e,q,name,x,y});
    if(t.a.size()>=2048)t.dump();
    return status;
}
}
#define clCreateCommandQueue measurement::queue
#define clEnqueueNDRangeKernel measurement::launch
