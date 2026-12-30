"""Fixed-yield, cold-process benchmark of a synthetic path law."""

import argparse
import csv
import ctypes as ct
import hashlib
import json
import os
import platform
import subprocess
import sys
import tempfile
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v1"))

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

import chain
from chain import A, B, EDGE, FREE, GATE, LANE, X, Y
from run import score, write

CASES = ("tilt", "high")
METHODS = ("direct", "cut", "conditioned")
ROOT = 2026123017
OUT = HERE / "results/2026-12-30/B4-002"
NREP, SIZE, WIDTH = 32, 1024, 4096
PTR = ct.c_void_p


def compile_kernel(tmp):
    lib = str(Path(tmp) / "propagate.so")
    subprocess.run(
        ["cc", "-std=c11", "-O3", "-fPIC", "-shared", str(HERE / "propagate.c"), "-o", lib],
        check=True,
    )
    f = ct.CDLL(lib).generate
    f.argtypes = [PTR, PTR, ct.c_int, ct.c_int, ct.c_int] + [PTR] * 7
    f.restype = ct.c_int
    return f


def kernel(m, method):
    left = GATE - 13 if method == "cut" else EDGE
    mass = chain.edge_mass(m, left)
    if method == "conditioned":
        q = chain.dirichlet(m.p, A, B)
        mass *= q[left + 13]
        transition = m.p.copy()
        transition[FREE] *= q
        transition[FREE] /= q[FREE, None]
        np.testing.assert_allclose(transition[FREE].sum(1), 1, rtol=1e-10)
    else:
        transition = m.p
    cdf = np.empty_like(m.cdf)
    for i in range(len(X)):
        cols = np.flatnonzero(m.p[i])
        row = np.cumsum(transition[i, cols])
        row[-1] = 1.0
        cdf[i, :] = np.pad(row, (0, 5 - len(row)), constant_values=1.0)[:4]
    return np.cumsum(mass / mass.sum()), cdf, m.dest.astype(np.int32)


def draw_batch(f, params, key, cut, size=SIZE):
    gen = np.random.PCG64(key)
    rng = gen.ctypes
    data = np.empty((size, WIDTH), dtype=np.int16)
    lengths = np.empty(size, dtype=np.int32)
    trial = np.empty(size, dtype=np.int64)
    totals = np.zeros(2, dtype=np.int64)
    status = f(
        rng.state,
        rng.next_double,
        cut,
        size,
        WIDTH,
        *(a.ctypes.data for a in (*params, data, lengths, trial, totals)),
    )
    if status:
        raise RuntimeError(f"aborted all output, kernel safety limit {status}")
    return data, lengths, trial, totals


def check(m, flat, sizes):
    offsets = np.r_[0, np.cumsum(sizes)]
    assert (sizes >= 13).all() and len(flat) == offsets[-1]
    assert flat.min() >= 0 and flat.max() < len(X)
    assert A[flat[offsets[:-1]]].all() and B[flat[offsets[1:] - 1]].all()
    assert (~FREE[flat]).sum() == 2 * len(sizes)
    legs = m.p[flat[:-1], flat[1:]] > 0
    legs[offsets[1:-1] - 1] = True
    assert legs.all()
    hits = np.flatnonzero(X[flat] == 0)
    first = hits[np.searchsorted(hits, offsets[:-1])]
    assert (first < offsets[1:]).all()
    return flat[first]


def one(dest, case, method):
    t = perf_counter()
    dest.mkdir(parents=True, exist_ok=False)
    cid, mid = CASES.index(case), METHODS.index(method)
    chain.ROOT = ROOT
    with tempfile.TemporaryDirectory() as tmp:
        fn = compile_kernel(tmp)
        built = perf_counter()
        m = chain.model(case)
        params = kernel(m, method)
        prep = perf_counter()
        shots = chain.held_shots(m, cid)
        eligible = np.array(
            [
                sum(r["candidate"] for r in shots if r["y"] == y and r["tick"] == 512) == 2
                for y in range(-6, 7)
            ]
        )
        write(dest, "shots.csv", shots)
        screened = perf_counter()
        all_rows = []
        batches = []
        filename = dest / "paths.parquet"
        schema = pa.schema(
            [
                ("replicate", pa.int16()),
                ("trial", pa.int64()),
                ("gate_y", pa.int8()),
                ("length", pa.int32()),
                ("nodes", pa.list_(pa.int16())),
            ]
        )
        with pq.ParquetWriter(filename, schema, compression="zstd") as archive:
            for rep in range(NREP):
                mark = perf_counter()
                data, sizes, ids, total = draw_batch(
                    fn, params, [ROOT, cid, mid, rep], int(method == "cut")
                )
                sampled = perf_counter()
                offsets = np.r_[0, sizes.cumsum()].astype(np.int32)
                flat = np.concatenate([a[:n] for a, n in zip(data, sizes, strict=True)])
                g = check(m, flat, sizes)
                assert ids[-1] == total[0] and np.all(np.diff(ids) > 0)
                if method == "conditioned":
                    assert total[0] == SIZE
                nodes = pa.ListArray.from_arrays(offsets, flat)
                archive.write_table(
                    pa.Table.from_arrays(
                        [np.full(SIZE, rep, dtype=np.int16), ids, Y[g], sizes - 1, nodes],
                        schema=schema,
                    )
                )
                all_rows.extend(
                    dict(replicate=rep, length=n, lane=lane, gate_y=y)
                    for n, lane, y in zip(
                        (sizes - 1).tolist(), LANE[g].tolist(), Y[g].tolist(), strict=True
                    )
                )
                elapsed = perf_counter() - mark
                batches.append(
                    dict(
                        replicate=rep,
                        attempts=int(total[0]),
                        steps=int(total[1]),
                        propose_s=sampled - mark,
                        check_s=elapsed - (sampled - mark),
                    )
                )
    sampled_end = perf_counter()
    restored = pq.read_table(filename).combine_chunks()
    assert len(restored) == NREP * SIZE
    values = restored["nodes"].chunk(0)
    g = check(m, values.values.to_numpy(), np.diff(values.offsets.to_numpy()))
    np.testing.assert_array_equal(Y[g], restored["gate_y"].to_numpy())
    np.testing.assert_array_equal(
        np.diff(values.offsets.to_numpy()) - 1, restored["length"].to_numpy()
    )
    _, gate, law, _ = chain.reference(m)
    # Reuse the frozen criterion with a separate bootstrap stream per method.
    result = score(all_rows, batches, gate, law, eligible, case, method, (cid, 91, mid))
    assert (result["case"], result["method"]) == (case, method)
    result["gate_tv"] = float(
        np.abs(np.bincount(g - GATE[0], minlength=13) / len(g) - gate).sum() / 2
    )
    result["pass_all"] = bool(result["full_pass"] and result["gate_tv"] <= 0.04)
    write(dest, "batches.csv", batches)
    result.update(
        compile_s=built - t,
        prep_s=prep - built,
        shots_s=screened - prep,
        sample_write_s=sampled_end - screened,
        audit_s=perf_counter() - sampled_end,
        draw_s=sum(r["propose_s"] for r in batches),
    )
    write(dest, "score.csv", [result])


def launch(dest):
    dest.mkdir(parents=True, exist_ok=False)
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )
    rows = []
    for case in CASES:
        for method in METHODS:
            path = dest / f"{case}-{method}"
            tick = perf_counter()
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(HERE / "fixed.py"),
                    "--out",
                    str(path),
                    "--task",
                    case,
                    method,
                ],
                check=True,
                env=env,
            )
            elapsed = perf_counter() - tick
            with (path / "score.csv").open() as f:
                row = next(csv.DictReader(f))
            row["cold_s"] = elapsed
            rows.append(row)
            print(case, method, round(elapsed, 3), row["pass_all"], flush=True)
    write(dest, "costs.csv", rows)
    ratios = []
    for cid, case in enumerate(CASES):
        mix = chain.stream(77, cid).multinomial(NREP, [1 / NREP] * NREP, size=4096)

        def timing(name):
            row = next(r for r in rows if r["case"] == case and r["method"] == name)
            with (dest / f"{case}-{name}" / "batches.csv").open() as f:
                batch = np.array(
                    [float(b["propose_s"]) + float(b["check_s"]) for b in csv.DictReader(f)]
                )
            return row, mix @ batch + float(row["cold_s"]) - batch.sum()

        for ref, other in (("direct", "cut"), ("direct", "conditioned"), ("conditioned", "cut")):
            base, sample_b = timing(ref)
            new, sample_n = timing(other)
            ok = base["pass_all"] == new["pass_all"] == "True"
            low, high = np.quantile(sample_b / sample_n, [0.025, 0.975])
            ratios.append(
                dict(
                    case=case,
                    baseline=ref,
                    candidate=other,
                    passed=ok,
                    cold_ratio=float(base["cold_s"]) / float(new["cold_s"]) if ok else None,
                    draw_ratio=float(base["draw_s"]) / float(new["draw_s"]) if ok else None,
                    conditional_low=low if ok else None,
                    conditional_high=high if ok else None,
                )
            )
    write(dest, "ratios.csv", ratios)
    (dest / "environment.json").write_text(
        json.dumps(
            dict(
                system=platform.platform(),
                python=platform.python_version(),
                numpy=np.__version__,
                pyarrow=pa.__version__,
                compiler=subprocess.check_output(["cc", "--version"], text=True).splitlines()[0],
                seed=ROOT,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--out", type=Path, default=OUT)
    cli.add_argument("--task", nargs=2)
    args = cli.parse_args()
    assert (
        hashlib.sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest()
        == (HERE / "protocol.sha256").read_text().split()[0]
    )
    if args.task:
        one(args.out, *args.task)
    else:
        launch(args.out)
