"""Fixed large-output synthetic benchmark. The parent only launches and times each arm."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v2"))
OUT = HERE / "results/2026-12-30/B4-003"
ROOT = 2026123031
BATCHES, SIZE = 32, 8192
ARMS = ("direct", "cut", "conditioned")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def evaluate(m, f, path, eligible, seed):
    """Reconstruct every trajectory from disk before computing grouped errors."""
    import numpy as np
    import pyarrow.parquet as pq

    file = pq.ParquetFile(path)
    assert file.num_row_groups == BATCHES
    blocks = []
    for i in range(BATCHES):
        chunk = file.read_row_group(i, use_threads=False).combine_chunks()
        assert len(chunk) == SIZE and (chunk["batch"].to_numpy() == i).all()
        assert (np.diff(chunk["trial"].to_numpy()) > 0).all()
        values = chunk["nodes"].chunk(0)
        sizes = np.diff(values.offsets.to_numpy())
        g = f.check(m, values.values.to_numpy(), sizes)
        blocks.append((g, sizes - 1))
    _, gate, cdf, _ = f.chain.reference(m)
    width = max(len(cdf), 1 + max(length.max() for _, length in blocks))
    cdf = np.pad(cdf, (0, width - len(cdf)), constant_values=1.0)
    sites = np.array([np.bincount(g - f.GATE[0], minlength=13) for g, _ in blocks])
    counts = np.array([np.bincount(f.LANE[g], minlength=3) for g, _ in blocks])
    sizes = np.array([np.bincount(length, minlength=width) for _, length in blocks])
    target = np.bincount(f.LANE[f.GATE], weights=gate, minlength=3)
    share = counts.mean(0) / SIZE
    good = eligible & ((sites > 0).sum(0) >= 8)
    two = all(share[j] >= 0.05 and good[f.LANE[f.GATE] == j].any() for j in (0, 2))
    mix = np.random.default_rng([ROOT, 91, seed]).multinomial(
        BATCHES, np.full(BATCHES, 1 / BATCHES), size=2048
    )
    mix = np.vstack([np.ones(BATCHES), mix]) / (SIZE * BATCHES)
    tv = np.abs(mix @ counts - target).sum(1) / 2
    ks = np.abs(mix @ sizes.cumsum(1) - cdf).max(1)
    tv95, ks95 = np.quantile(tv[1:], 0.95), np.quantile(ks[1:], 0.95)
    gate_tv = np.abs(sites.mean(0) / SIZE - gate).sum() / 2
    return dict(
        tv=tv[0],
        ks=ks[0],
        tv95=tv95,
        ks95=ks95,
        gate_tv=gate_tv,
        two=bool(two),
        lower=share[0],
        upper=share[2],
        n=SIZE * BATCHES,
        passed=bool(two and tv95 <= 0.08 and ks95 <= 0.08 and gate_tv <= 0.04),
    )


def produce(path, arm):
    t = perf_counter()
    import numpy as np
    import pyarrow as pa
    import pyarrow.parquet as pq
    import fixed as f

    path.mkdir(parents=True, exist_ok=False)
    f.chain.ROOT = ROOT
    cpu = perf_counter()
    mid = ARMS.index(arm)
    m = f.chain.model("high")
    params = f.kernel(m, arm)
    shots = f.chain.held_shots(m, 0)
    eligible = np.array(
        [
            sum(r["candidate"] for r in shots if r["y"] == y and r["tick"] == 512) == 2
            for y in range(-6, 7)
        ]
    )
    f.write(path, "shots.csv", shots)
    schema = pa.schema(
        [("batch", pa.int16()), ("trial", pa.int64()), ("nodes", pa.list_(pa.int16()))]
    )
    raw = path / "paths.parquet"
    batches = []
    with tempfile.TemporaryDirectory() as tmp:
        fn = f.compile_kernel(tmp)
        ready = perf_counter()
        with pq.ParquetWriter(raw, schema, compression="zstd") as archive:
            for rep in range(BATCHES):
                mark = perf_counter()
                data, sizes, ids, total = f.draw_batch(
                    fn, params, [ROOT, 10, mid, rep], int(arm == "cut"), size=SIZE
                )
                sampled = perf_counter()
                offsets = np.r_[0, sizes.cumsum()].astype(np.int32)
                flat = np.concatenate([a[:n] for a, n in zip(data, sizes, strict=True)])
                assert ids[-1] == total[0] and (np.diff(ids) > 0).all()
                if arm == "conditioned":
                    assert total[0] == SIZE
                archive.write_table(
                    pa.Table.from_arrays(
                        [
                            np.full(SIZE, rep, dtype=np.int16),
                            ids,
                            pa.ListArray.from_arrays(offsets, flat),
                        ],
                        schema=schema,
                    )
                )
                batches.append(
                    dict(
                        batch=rep,
                        attempts=int(total[0]),
                        steps=int(total[1]),
                        draw_s=sampled - mark,
                        write_s=perf_counter() - sampled,
                    )
                )
    saved = perf_counter()
    result = evaluate(m, f, raw, eligible, mid)
    result.update(
        arm=arm,
        sha256=digest(raw),
        attempts=sum(b["attempts"] for b in batches),
        steps=sum(b["steps"] for b in batches),
        draw_s=sum(b["draw_s"] for b in batches),
        startup_s=cpu - t,
        prep_s=ready - cpu,
        output_s=saved - ready,
        audit_s=perf_counter() - saved,
    )
    f.write(path, "batches.csv", batches)
    (path / "result.json").write_text(json.dumps(result, indent=2) + "\n")


def main(dest):
    dest.mkdir(parents=True, exist_ok=False)
    rows = {}
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
    )
    for arm in ARMS:
        t = perf_counter()
        subprocess.run(
            [
                sys.executable,
                "-B",
                str(HERE / "production.py"),
                "--out",
                str(dest / arm),
                "--task",
                arm,
            ],
            env=env,
            check=True,
        )
        elapsed = perf_counter() - t
        result = json.loads((dest / arm / "result.json").read_text())
        assert result["arm"] == arm
        rows[arm] = dict(**result, cold_s=elapsed)
        print(arm, elapsed, result["passed"], flush=True)
    ratios = {}
    for a, b in (("direct", "cut"), ("direct", "conditioned"), ("conditioned", "cut")):
        if rows[a]["passed"] and rows[b]["passed"]:
            ratios[a + "_over_" + b] = rows[a]["cold_s"] / rows[b]["cold_s"]
    (dest / "summary.json").write_text(json.dumps(dict(rows=rows, ratios=ratios), indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--out", type=Path, default=OUT)
    cli.add_argument("--task", choices=ARMS)
    args = cli.parse_args()
    assert digest(HERE / "PROTOCOL.md") == (HERE / "protocol.sha256").read_text().split()[0]
    if args.task:
        produce(args.out, args.task)
    else:
        main(args.out)
