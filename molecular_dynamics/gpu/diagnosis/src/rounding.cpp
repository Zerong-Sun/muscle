// Run candidate rows on the actual OpenCL device. Keep only one batch resident.
#define CL_SILENCE_DEPRECATION
#include <OpenCL/opencl.h>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

static void check(cl_int status) {
    if (status!=CL_SUCCESS) throw std::runtime_error("OpenCL error "+std::to_string(status));
}
int main(int argc, char** argv) {
    if (argc!=2) return 1;
    std::ifstream stream(argv[1]);
    std::string code((std::istreambuf_iterator<char>(stream)),{});
    const char* source=code.c_str();
    cl_device_id gpu;
    check(clGetDeviceIDs(nullptr, CL_DEVICE_TYPE_GPU, 1, &gpu, nullptr));
    char name[256]={};
    check(clGetDeviceInfo(gpu, CL_DEVICE_NAME, sizeof name, name, nullptr));
    std::cerr << name << std::endl;
    cl_int status;
    auto ctx=clCreateContext(nullptr,1,&gpu,nullptr,nullptr,&status);
    check(status);
    auto queue=clCreateCommandQueue(ctx,gpu,0,&status);
    check(status);
    auto prog=clCreateProgramWithSource(ctx,1,&source,nullptr,&status);
    check(status);
    status=clBuildProgram(prog,1,&gpu,"-cl-std=CL1.2 -cl-mad-enable -cl-no-signed-zeros",nullptr,nullptr);
    if (status!=CL_SUCCESS) {
        char log[8192]={};
        clGetProgramBuildInfo(prog,gpu,CL_PROGRAM_BUILD_LOG,sizeof log,log,nullptr);
        std::cerr << log << std::endl;
        check(status);
    }
    auto kernel=clCreateKernel(prog,"sample",&status);
    check(status);
    unsigned shape[2];
    while (std::fread(shape,sizeof(unsigned),2,stdin)==2) {
        size_t n=shape[0], m=shape[1];
        if (!n || !m || n*m>(1u<<23)) return 2;
        std::vector<float> params(24*m), grid(n);
        if (std::fread(grid.data(),4,n,stdin)!=n || std::fread(params.data(),4,24*m,stdin)!=24*m) return 3;
        std::vector<cl_float2> result(n*2*m);
        auto p=clCreateBuffer(ctx,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,4*params.size(),params.data(),&status);
        check(status);
        auto x=clCreateBuffer(ctx,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,4*grid.size(),grid.data(),&status);
        check(status);
        size_t bytes=result.size()*sizeof(cl_float2);
        auto y=clCreateBuffer(ctx,CL_MEM_WRITE_ONLY,bytes,nullptr,&status);
        check(status);
        check(clSetKernelArg(kernel,0,sizeof p,&p));
        check(clSetKernelArg(kernel,1,sizeof x,&x));
        check(clSetKernelArg(kernel,2,sizeof y,&y));
        size_t global[]={2*n,m};
        check(clEnqueueNDRangeKernel(queue,kernel,2,nullptr,global,nullptr,0,nullptr,nullptr));
        check(clEnqueueReadBuffer(queue,y,CL_TRUE,0,bytes,result.data(),0,nullptr,nullptr));
        check(clReleaseMemObject(y));
        check(clReleaseMemObject(x));
        check(clReleaseMemObject(p));
        if (std::fwrite(result.data(),1,bytes,stdout)!=bytes || std::fflush(stdout)) return 4;
    }
    clReleaseKernel(kernel);
    clReleaseProgram(prog);
    clReleaseCommandQueue(queue);
    clReleaseContext(ctx);
}
