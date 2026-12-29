"""Equal-weight C-alpha contact frequencies, strict distance < 0.8 nm."""

import ctypes as ct
from pathlib import Path
from time import perf_counter

import numpy as np

_PTR, _UINT, _INT, _SIZE, _ULONG = ct.c_void_p, ct.c_uint, ct.c_int, ct.c_size_t, ct.c_uint64
_FRAMEWORK = "/System/Library/Frameworks/OpenCL.framework/OpenCL"
_FLAG = np.uint32(1 << 31)


def _frames(frames):
    x = np.ascontiguousarray(frames, dtype=np.float32)
    if x.ndim != 3 or x.shape[-1] != 3 or not (0 < len(x) < 2**31) or not (0 < x.shape[1] < 2**32):
        raise ValueError("Expected nonempty C-alpha positions (frames, residues, 3)")
    if not np.isfinite(x).all():
        raise ValueError("Non-finite coordinates")
    return x


def _reference(x, i, j):
    # Match the v1 evaluator after the common float32 input boundary.
    xyz = x.astype(np.float64)
    counts = np.zeros(len(i), dtype=np.int64)
    step = max(1, 500_000 // max(1, len(i)))
    for start in range(0, len(x), step):
        batch = xyz[start : start + step]
        distances = np.linalg.norm(batch[:, i] - batch[:, j], axis=-1)
        counts += np.count_nonzero(distances < 0.8, axis=0)
    return counts


def cpu(frames):
    """NumPy reference for compute(). Both return a symmetric float64 matrix."""
    x = _frames(frames)
    n = x.shape[1]
    i, j = np.triu_indices(n, 1)
    answer = np.eye(n, dtype=np.float64)
    answer[i, j] = answer[j, i] = _reference(x, i, j) / len(x)
    return answer


def _repair(x, counts):
    i, j = np.nonzero(np.triu(counts & _FLAG))
    if len(i):
        counts[i, j] = counts[j, i] = _reference(x, i, j)
    return len(i)


def _check(rc, op):
    if rc:
        raise RuntimeError(f"{op} returned OpenCL error {rc}")


def _api():
    api = ct.CDLL(_FRAMEWORK)

    def bind(name, result, *args):
        fn = getattr(api, "cl" + name)
        fn.restype = result
        fn.argtypes = args

    p, u, s, b = _PTR, _UINT, _SIZE, _ULONG
    bind("GetPlatformIDs", _INT, u, p, p)
    bind("GetDeviceIDs", _INT, p, b, u, p, p)
    bind("GetDeviceInfo", _INT, p, u, s, p, p)
    bind("CreateContext", p, p, u, p, p, p, p)
    bind("CreateCommandQueue", p, p, p, b, p)
    bind("CreateProgramWithSource", p, p, u, p, p, p)
    bind("BuildProgram", _INT, p, u, p, ct.c_char_p, p, p)
    bind("GetProgramBuildInfo", _INT, p, p, u, s, p, p)
    bind("CreateKernel", p, p, ct.c_char_p, p)
    bind("CreateBuffer", p, p, b, s, p, p)
    bind("SetKernelArg", _INT, p, u, s, p)
    for mode in ("Read", "Write"):
        bind(f"Enqueue{mode}Buffer", _INT, p, p, u, s, s, p, u, p, p)
    bind("EnqueueNDRangeKernel", _INT, p, p, u, p, p, p, u, p, p)
    bind("GetEventProfilingInfo", _INT, p, u, s, p, p)
    for obj in ("Context", "CommandQueue", "Program", "Kernel", "MemObject", "Event"):
        bind("Release" + obj, _INT, p)
    return api


class DeviceStats:
    """One reusable in-order queue on the first macOS OpenCL GPU. No CPU fallback."""

    def __init__(self):
        cl = self.cl = _api()
        self.buffers = {}
        self.resources = []
        self.last = {}
        platform, device = _PTR(), _PTR()
        _check(cl.clGetPlatformIDs(1, ct.byref(platform), None), "platform")
        _check(cl.clGetDeviceIDs(platform, 4, 1, ct.byref(device), None), "GPU")
        name = ct.create_string_buffer(1024)
        _check(cl.clGetDeviceInfo(device, 0x102B, len(name), name, None), "device name")
        self.device = name.value.decode()
        try:
            self.ctx = self._new("Context", None, 1, ct.byref(device), None, None)
            self.queue = self._new("CommandQueue", self.ctx, device, 2)  # profiling
            source = ct.c_char_p(Path(__file__).with_name("contacts.cl").read_bytes())
            prog = self._new("ProgramWithSource", self.ctx, 1, ct.byref(source), None)
            rc = cl.clBuildProgram(prog, 1, ct.byref(device), b"-cl-std=CL1.2", None, None)
            if rc:
                log = ct.create_string_buffer(32768)
                cl.clGetProgramBuildInfo(prog, device, 0x1183, len(log), log, None)
                raise RuntimeError(f"OpenCL build {rc}: {log.value.decode(errors='replace')}")
            self.kernel = self._new("Kernel", prog, b"contacts")
        except BaseException:
            self.close()
            raise

    def _new(self, kind, *args):
        error = _INT()
        handle = getattr(self.cl, "clCreate" + kind)(*args, ct.byref(error))
        _check(error.value, kind)
        if kind != "Buffer":
            self.resources.append((kind.removesuffix("WithSource"), handle))
        return _PTR(handle)

    def _buffer(self, flags, size):
        entry = self.buffers.get(flags)
        if entry is None or entry[1] < size:
            handle = self._new("Buffer", self.ctx, flags, size, None)
            if entry:
                self.cl.clReleaseMemObject(entry[0])
            self.buffers[flags] = handle, size
        return self.buffers[flags][0]

    def _duration(self, event):
        times = []
        for key in (0x1282, 0x1283):  # CL_PROFILING_COMMAND_START / END
            t = _ULONG()
            rc = self.cl.clGetEventProfilingInfo(event, key, ct.sizeof(t), ct.byref(t), None)
            if rc:
                return None
            times.append(t.value)
        return (times[1] - times[0]) * 1e-9

    def compute(self, frames):
        """Return all contact frequencies, including diagonal 1. No PBC or pair mask."""
        if not self.resources:
            raise RuntimeError("DeviceStats has been closed")
        start = perf_counter()
        x = _frames(frames)
        n = x.shape[1]
        counts = np.empty((n, n), dtype=np.uint32)
        src, dst = self._buffer(4, x.nbytes), self._buffer(2, counts.nbytes)
        cl, q, k = self.cl, self.queue, self.kernel
        for i, arg in enumerate((src, dst, _UINT(len(x)), _UINT(n))):
            _check(cl.clSetKernelArg(k, i, ct.sizeof(arg), ct.byref(arg)), f"arg {i}")
        up, run, down = events = (_PTR(), _PTR(), _PTR())
        size = (_SIZE * 2)(n, n)
        try:
            _check(
                cl.clEnqueueWriteBuffer(
                    q, src, 1, 0, x.nbytes, x.ctypes.data, 0, None, ct.byref(up)
                ),
                "upload",
            )
            _check(
                cl.clEnqueueNDRangeKernel(q, k, 2, None, size, None, 0, None, ct.byref(run)),
                "contacts",
            )
            _check(
                cl.clEnqueueReadBuffer(
                    q, dst, 1, 0, counts.nbytes, counts.ctypes.data, 0, None, ct.byref(down)
                ),
                "download",
            )
            timings = [self._duration(event) for event in events]
        finally:
            for event in events:
                if event:
                    cl.clReleaseEvent(event)
        repair_start = perf_counter()
        repaired = _repair(x, counts)
        result = counts.astype(np.float64) / len(x)
        end = perf_counter()
        self.last = dict(
            device=self.device,
            frames=len(x),
            nca=n,
            rechecked_pairs=repaired,
            input_bytes=x.nbytes,
            output_bytes=counts.nbytes,
            upload_s=timings[0],
            kernel_s=timings[1],
            download_s=timings[2],
            repair_and_normalize_s=end - repair_start,
            wall_s=end - start,
        )
        return result

    def close(self):
        for handle, _ in self.buffers.values():
            self.cl.clReleaseMemObject(handle)
        self.buffers.clear()
        while self.resources:
            kind, handle = self.resources.pop()
            getattr(self.cl, "clRelease" + kind)(handle)

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()
