"""Run a new prespecified comparison using the same frozen resampler."""

import csv
import ctypes as ct
import importlib.util
import json
import os
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("followup_engine", HERE.parent / "engine.py")
e = importlib.util.module_from_spec(spec)
spec.loader.exec_module(e)
e.N = e_N = 576
e.SEED = 2026123003
e.NAMES = (*e.NAMES, "pilot", "pilot")
NAMES = {0: "direct", 7: "pilot4", 8: "pilot1", 9: "stratified"}
pa.set_cpu_count(1)
pa.set_io_thread_count(1)


def now():
    return np.array([time.perf_counter(), time.process_time()])


def compile_dll(tmp):
    raw = (e.HERE / "walk.c").read_text()
    if raw.count("#define N 96") != 1:
        raise ValueError("unexpected walk.c")
    src = raw.replace("#define N 96", f"#define N {e.N}") + (HERE / "strata.c").read_text()
    code = Path(tmp) / "extension.c"
    code.write_text(src)
    lib = str(Path(tmp) / "walk.so")
    subprocess.run(
        [
            "cc",
            "-std=c99",
            "-Wall",
            "-Werror",
            "-fPIC",
            "-shared",
            "-O3",
            "-ffp-contract=off",
            "-o",
            lib,
            str(code),
            "-lm",
        ],
        check=True,
        env={**os.environ, "TMPDIR": tmp},
    )
    dll = ct.CDLL(lib)
    f = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    b = np.ctypeslib.ndpointer(dtype=np.uint8, flags="C_CONTIGUOUS")
    common = [f, f, b, f, f, f, f, f, f, f, f]
    dll.walk.argtypes = [ct.c_int] * 4 + common + [b, f]
    dll.single.argtypes = [ct.c_int] * 3 + common
    return dll


def once(dll, data, arm, rep):
    if arm in (0, 7):
        e.BLOCK = 4
        meta, flux, roots, _, _, _, _ = e.sample(dll, data, 6, arm, rep)
        meta["method"] = NAMES[arm]
        meta["count_error"] = 0.0
    else:
        e.BLOCK = 1
        n = e.N
        bins, priority, warm, fallback = e.policy(data, 6, arm, rep)
        dt = data[3]
        ticks = warm + e.LENGTH
        stratified = arm == 9

        def draw(channel, *shape):
            return e.rng(6, arm, rep, channel).random(shape)

        flux = np.zeros(ticks)
        roots = np.zeros(n)
        audit = np.zeros(n + 5)
        code = dll.single(
            int(stratified),
            warm,
            ticks,
            data[4],
            np.cumsum(data[2]),
            bins,
            priority,
            draw(0, n),
            draw(1, ticks, e.S if stratified else n),
            draw(2, ticks, n),
            draw(3, ticks, e.S),
            flux,
            roots,
            audit,
        )
        if code or not np.all(np.isfinite(audit)) or np.any(roots < 0):
            raise ArithmeticError("audit failed", code)
        f = flux[warm:]
        if abs(roots.sum() - f.sum()) > 1e-10 or abs(audit[4:-1].sum() - 1) > 1e-10:
            raise ArithmeticError("ancestor ledger failed")
        meta = dict(
            height=6,
            method=NAMES[arm],
            rep=rep,
            warm=warm,
            trial_ticks=(e.BURN - warm) * n,
            steps=ticks * n,
            blocks=ticks,
            stream=f"{e.SEED}/6/{arm}/{rep}",
            fallback=int(fallback),
            mass_error=audit[2],
            bin_error=audit[1],
            expected_error=audit[0],
            observed_drift=audit[3] / ticks,
            final_roots=int((audit[4:-1] > 0).sum()),
            end_ess=1 / (audit[4:-1] @ audit[4:-1]),
            origin_ess=roots.sum() ** 2 / (roots @ roots) if roots.sum() else 0.0,
            weight=f.sum(),
            flux=f.sum() / (e.LENGTH * dt),
            early=f[: len(f) // 2].sum() * 2 / (e.LENGTH * dt),
            late=f[len(f) // 2 :].sum() * 2 / (e.LENGTH * dt),
            count_error=audit[-1],
        )
    if meta["steps"] + meta["trial_ticks"] != e.N * (e.BURN + e.LENGTH):
        raise ArithmeticError("budget mismatch")
    return meta, flux.reshape(-1, 8 // e.BLOCK).sum(1), roots


def generate(out):
    e.check_plan()
    if e.digest(HERE / "PROTOCOL.md") != (HERE / "PROTOCOL.sha256").read_text().split()[0]:
        raise ValueError("extension protocol changed")
    if not out.resolve().is_relative_to(e.HERE):
        raise ValueError("output outside C2")
    out.mkdir(parents=True, exist_ok=False)
    rows = []
    blocks = []
    roots = []
    t = now()
    with tempfile.TemporaryDirectory(dir=str(HERE)) as tmp:
        dll = compile_dll(tmp)
        compile_wall, compile_cpu = now() - t
        data = e.model(6)
        for r in range(e.REPEATS):
            for j in range(4):
                arm = list(NAMES)[(j + r) % 4]
                start = now()
                meta, curve, family = once(dll, data, arm, r)
                wall, cpu = now() - start
                rows.append(dict(**meta, wall_s=wall, cpu_s=cpu))
                roots.append(family)
                blocks.append(curve)
            if r % 8 == 7 or r == 0:
                print(r + 1, round((now() - t)[0], 3), flush=True)
    start = now()
    with (out / "runs.csv").open("x", newline="") as stream:
        wr = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
    for name, items, key, value in (
        ("blocks", blocks, "block", "weight"),
        ("families", roots, "root", "arrived"),
    ):
        table = pa.table(
            dict(
                run=np.repeat(np.arange(len(rows), dtype=np.int16), list(map(len, items))),
                **{
                    key: np.concatenate([np.arange(len(x), dtype=np.int16) for x in items]),
                    value: np.concatenate(items),
                },
            )
        )
        path = out / (name + ".parquet")
        pq.write_table(table, path, compression="zstd", compression_level=7)
        if not pq.read_table(path, use_threads=False).equals(table):
            raise ArithmeticError("parquet roundtrip")
    archive_wall, archive_cpu = now() - start
    wall, cpu = now() - t
    meta = dict(
        seed=e.SEED,
        block_ticks=8,
        compile_wall=compile_wall,
        compile_cpu=compile_cpu,
        archive_wall=archive_wall,
        archive_cpu=archive_cpu,
        wall_s=wall,
        cpu_s=cpu,
        code={
            k: e.digest(HERE / k)
            for k in ("run.py", "strata.c", "PROTOCOL.md", "../walk.c", "../engine.py")
        },
        outputs={p.name: e.digest(p) for p in sorted(out.iterdir())},
    )
    (out / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=e.HERE / "results/2026-12-30/C2-002")
    generate(parser.parse_args().out)
