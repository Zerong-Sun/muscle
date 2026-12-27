#!/bin/sh
set -eu
date '+%Y-%m-%d %H:%M:%S %z'
sw_vers
uname -m
clang++ --version
python3 -c 'import numpy,openmm,sys;print(sys.version,numpy.__version__,openmm.__version__,openmm.version.git_revision)'
python3 - <<'PY'
import ctypes as c
L=c.CDLL('/System/Library/Frameworks/OpenCL.framework/OpenCL')
p=c.c_void_p();d=c.c_void_p()
assert L.clGetPlatformIDs(1,c.byref(p),None)==0
assert L.clGetDeviceIDs(p,c.c_ulonglong(4),1,c.byref(d),None)==0
for k,name in [(0x102b,'Device'),(0x102d,'Driver'),(0x102f,'Version'),(0x1030,'Extensions'),(0x1002,'ComputeUnits'),(0x1023,'LocalMem'),(0x101f,'GlobalMem'),(0x1025,'ProfilingResolution')]:
    s=c.create_string_buffer(8192);n=c.c_size_t()
    assert L.clGetDeviceInfo(d,k,c.sizeof(s),s,c.byref(n))==0
    print(name,s.value.decode() if k>=0x102b else int.from_bytes(s.raw[:n.value],'little'))
PY
