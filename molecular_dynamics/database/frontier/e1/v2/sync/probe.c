// Local OpenCL host-call timing for the E1 Villin probe only. No data buffers are read.
#include <OpenCL/opencl.h>
#include <pthread.h>
#include <stdint.h>
#include <stdatomic.h>
#include <stdio.h>
#include <time.h>

typedef struct {
    uint64_t start, stop, bytes;
    const char *op;
    int on_main, code;
} Sample;

enum { capacity = 65536 };
static Sample records[capacity];
static unsigned count;
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static _Atomic int recording;

uint64_t e1_clock(void) {
    return clock_gettime_nsec_np(CLOCK_UPTIME_RAW);
}

void e1_begin(void) {
    pthread_mutex_lock(&lock);
    count = 0;
    recording = 1;
    pthread_mutex_unlock(&lock);
}

int e1_save(const char *filename) {
    pthread_mutex_lock(&lock);
    recording = 0;
    pthread_mutex_unlock(&lock);
    if (!count || count > capacity) return -1;
    FILE *out = fopen(filename, "wx");
    if (!out) return -2;
    fprintf(out, "start_ns,stop_ns,op,bytes,main,code\n");
    for (unsigned i = 0; i < count; i++) {
        Sample r = records[i];
        fprintf(out, "%llu,%llu,%s,%llu,%d,%d\n", r.start, r.stop, r.op, r.bytes, r.on_main, r.code);
    }
    return fclose(out);
}

static uint64_t start_ns(void) {
    return recording ? e1_clock() : 0;
}

static void sample(uint64_t start, const char *op, size_t bytes, int code) {
    if (!start) return;
    uint64_t stop = e1_clock();
    pthread_mutex_lock(&lock);
    if (recording) {
        if (count < capacity)
            records[count] = (Sample){start, stop, bytes, op, pthread_main_np(), code};
        ++count;
    }
    pthread_mutex_unlock(&lock);
}

static cl_int finish(cl_command_queue q) {
    uint64_t t = start_ns();
    cl_int rc = clFinish(q);
    sample(t, "finish", 0, rc);
    return rc;
}

static cl_int wait_events(cl_uint n, const cl_event *events) {
    uint64_t t = start_ns();
    cl_int rc = clWaitForEvents(n, events);
    sample(t, "wait", 0, rc);
    return rc;
}

static cl_int read_buffer(cl_command_queue q, cl_mem buf, cl_bool block, size_t off, size_t n,
                          void *data, cl_uint k, const cl_event *wait, cl_event *event) {
    uint64_t t = start_ns();
    cl_int rc = clEnqueueReadBuffer(q, buf, block, off, n, data, k, wait, event);
    sample(t, block ? "read" : "submit_read", n, rc);
    return rc;
}

static cl_int write_buffer(cl_command_queue q, cl_mem buf, cl_bool block, size_t off, size_t n,
                           const void *data, cl_uint k, const cl_event *wait, cl_event *event) {
    uint64_t t = start_ns();
    cl_int rc = clEnqueueWriteBuffer(q, buf, block, off, n, data, k, wait, event);
    sample(t, block ? "write" : "submit_write", n, rc);
    return rc;
}

static void *map_buffer(cl_command_queue q, cl_mem buf, cl_bool block, cl_map_flags mode,
                        size_t off, size_t n, cl_uint k, const cl_event *wait, cl_event *event,
                        cl_int *status) {
    uint64_t t = start_ns();
    void *p = clEnqueueMapBuffer(q, buf, block, mode, off, n, k, wait, event, status);
    sample(t, block ? "map" : "submit_map", n, status ? *status : (p ? 0 : -1));
    return p;
}

// dyld redirects these five OpenCL calls from other images in this process only.
__attribute__((used,section("__DATA,__interpose")))
static const struct { const void *probe, *entry; } calls[] = {
    {finish, clFinish}, {wait_events, clWaitForEvents}, {read_buffer, clEnqueueReadBuffer},
    {write_buffer, clEnqueueWriteBuffer}, {map_buffer, clEnqueueMapBuffer}
};
