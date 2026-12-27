// Evaluate the same binary32 distances on the default Apple OpenCL GPU.
#define CL_SILENCE_DEPRECATION
#include <OpenCL/opencl.h>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

static void check(cl_int status) {
    if (status != CL_SUCCESS) throw std::runtime_error("OpenCL status " + std::to_string(status));
}

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    std::ifstream f(argv[1]);
    if (!f) return 1;
    std::string code((std::istreambuf_iterator<char>(f)), {});
    const char* source = code.c_str();
    cl_device_id gpu;
    check(clGetDeviceIDs(nullptr, CL_DEVICE_TYPE_GPU, 1, &gpu, nullptr));
    char name[256] = {};
    check(clGetDeviceInfo(gpu, CL_DEVICE_NAME, sizeof name, name, nullptr));
    std::cerr << name << std::endl;
    cl_int status;
    auto ctx = clCreateContext(nullptr, 1, &gpu, nullptr, nullptr, &status);
    check(status);
    auto queue = clCreateCommandQueue(ctx, gpu, 0, &status);
    check(status);
    auto prog = clCreateProgramWithSource(ctx, 1, &source, nullptr, &status);
    check(status);
    status = clBuildProgram(prog, 1, &gpu, "-cl-std=CL1.2", nullptr, nullptr);
    if (status != CL_SUCCESS) {
        char log[8192] = {};
        clGetProgramBuildInfo(prog, gpu, CL_PROGRAM_BUILD_LOG, sizeof log, log, nullptr);
        std::cerr << log << std::endl;
        check(status);
    }
    auto kernel = clCreateKernel(prog, "screen", &status);
    check(status);
    constexpr size_t n = 1u << 23;
    std::vector<cl_float2> values(n);
    size_t bytes = n*sizeof(cl_float2);
    auto out = clCreateBuffer(ctx, CL_MEM_WRITE_ONLY, bytes, nullptr, &status);
    check(status);
    check(clSetKernelArg(kernel, 0, sizeof out, &out));
    check(clEnqueueNDRangeKernel(queue, kernel, 1, nullptr, &n, nullptr, 0, nullptr, nullptr));
    check(clEnqueueReadBuffer(queue, out, CL_TRUE, 0, bytes, values.data(), 0, nullptr, nullptr));
    check(clReleaseMemObject(out));
    check(clReleaseKernel(kernel));
    check(clReleaseProgram(prog));
    check(clReleaseCommandQueue(queue));
    check(clReleaseContext(ctx));
    return std::fwrite(values.data(), 1, bytes, stdout) != bytes;
}
