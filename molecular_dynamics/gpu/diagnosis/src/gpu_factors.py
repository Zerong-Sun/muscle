"""Check all binary32 r in [0.5,1) on macOS OpenCL. Isolated factor only."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from radial_scan import TABLE, fit, reference, unpack


def function(name, candidate):
    c, k, p = candidate
    def lit(x):
        return float(x).hex()+"f"
    def chain(co):
        v = lit(co[-1])
        for a in co[-2::-1]:
            v = f"fma({v}, zz, {lit(a)})"
        return v
    z = f"r-{lit(c)}"
    if k:
        z = f"fma({lit(k)}, r*r, {z})"
    return f"""inline float {name}(float r) {{
    float z = {z};
    float zz = z*z;
    float v = fma({chain(p.coef[1::2])}, z, {chain(p.coef[::2])});
    return v*v;
}}
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="new directory for CSV and OpenCL source")
    args = parser.parse_args()
    base = unpack(json.loads(TABLE.read_text()), "dual_scale", 6)
    code = function("original", base) + function("far8", fit(8, 0., 0.75, 0.5))
    code += """__kernel void screen(__global float2* result) {
    uint i = get_global_id(0);
    float r = as_float(0x3f000000u+i);
    result[i] = (float2)(original(r), far8(r));
}
"""
    with tempfile.TemporaryDirectory() as tmp:
        exe, kernel = Path(tmp)/"screen", Path(tmp)/"screen.cl"
        kernel.write_text(code)
        subprocess.run(["clang++", "-std=c++17", "-O2", Path(__file__).with_name("screen_factors.cpp"),
                        "-framework", "OpenCL", "-o", exe], check=True)
        run = subprocess.run([exe, kernel], check=True, capture_output=True)
    device = run.stderr.decode().strip().splitlines()[-1]
    n = 1 << 23
    values = np.frombuffer(run.stdout, np.float32).reshape(n, 2)
    assert np.isfinite(values).all() and np.min(values) > 0
    sse, worst = np.zeros(2), np.zeros(2)
    chunk = 1 << 18
    for start in range(0, n, chunk):
        r = 0.5 + np.arange(start, start+chunk)/2**24
        delta = values[start:start+chunk]-reference(r)[:, None]
        sse += (delta*delta).sum(axis=0)
        worst = np.maximum(worst, np.abs(delta).max(axis=0))
    def report(f):
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["gpu", "case", "count", "rms_S", "max_abs_S", "S_at_half"])
        for i, case in enumerate(("V2", "far8")):
            writer.writerow([device, case, n, f"{np.sqrt(sse[i]/n):.10g}",
                             f"{worst[i]:.10g}", f"{values[0,i]:.10g}"])
    report(sys.stdout)
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        with (args.out/"screen.cl").open("x") as f:
            f.write(code)
        with (args.out/"gpu.csv").open("x") as f:
            report(f)


if __name__ == "__main__":
    main()
