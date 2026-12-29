"""Cost per accepted estimate, on the frozen C2-003 budget grid."""

import argparse
import importlib.util
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import analyze as a
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from run import table
from scipy.stats import t

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ext", HERE.parent / "extension/run.py")
ext = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ext)
e = ext.e
GRID = (24, 48, 96, 192, 384, 576, 1152)
ARMS = (0, 8, 9)
OUT = a.BASE / "C2-003"
TIME = time.perf_counter


def one(dll, model, arm, r):
    n = e.N
    if not arm:
        e.BLOCK = 4
        row, curve, anc, *_ = e.sample(dll, model, 6, 0, r)
        return row, curve[-2048:].reshape(32, -1).sum(1), anc
    e.BLOCK = 1
    bins, priority, warm, failed = e.policy(model, 6, arm, r)
    if failed:
        raise ArithmeticError("lost pilot support")
    ticks = warm + e.LENGTH

    def sample(channel, *shape):
        return e.rng(6, arm, r, channel).random(shape)

    curve = np.zeros(ticks)
    anc = np.zeros(n)
    audit = np.zeros(n + 5)
    status = dll.single(
        int(arm == 9),
        warm,
        ticks,
        model[4],
        np.cumsum(model[2]),
        bins,
        priority,
        sample(0, n),
        sample(1, ticks, 18 if arm == 9 else n),
        sample(2, ticks, n),
        sample(3, ticks, 18),
        curve,
        anc,
        audit,
    )
    if status or not np.all(np.isfinite(audit)) or abs(audit[4:-1].sum() - 1) > 1e-10:
        raise ArithmeticError("walk failed")
    row = dict(
        steps=n * ticks,
        trial_ticks=4608,
        warm=warm,
        weight=curve[warm:].sum(),
        final_roots=int((audit[4:-1] > 0).sum()),
        mass_error=audit[2],
        bin_error=audit[1],
        expected_error=audit[0],
        count_error=audit[-1],
    )
    return row, curve[warm:].reshape(32, -1).sum(1), anc


def decision(data, arm, n, seed):
    x = data["chunks"].reshape(64, 32)
    anc = data["roots"].reshape(64, n)
    ref = e.truth(6)
    u = ref["flux"] * ref["dt"] * e.LENGTH
    a0 = data["weight"]
    np.testing.assert_allclose(x.sum(1), a0, rtol=1e-11, atol=1e-12)
    np.testing.assert_allclose(anc.sum(1), a0, rtol=1e-11, atol=1e-12)
    if np.any(data["steps"] + data["trial_ticks"] != n * 12288):
        raise ArithmeticError("budget mismatch")
    j = a0 / u
    delta = (x[:, :16].sum(1) - x[:, 16:].sum(1)) * 2 / u
    drift = abs(delta.mean()) + 1.96 * delta.std(ddof=1) / 8
    q, b, alpha, _, _ = e.model(6)
    k, _, _, rate = e.solve(q, b, alpha)
    warm = int(data["warm"][0])
    steady = float(alpha @ np.linalg.matrix_power(k, warm) @ b / rate - 1)
    radius = t.ppf(1 - 0.025 / 4, 63) * j.std(ddof=1) / 8
    lo = j.mean() - radius
    hi = j.mean() + radius
    err = max(data[key].max() for key in ("mass_error", "expected_error", "bin_error"))
    verdict = a.gates(a0, anc, data["rep"], True, steady, drift, lo, hi, err)
    indices = np.random.Generator(np.random.Philox([seed, n, arm, 110])).integers(
        64, size=(10000, 64)
    )
    ci = np.quantile(j[indices].mean(1), [0.025, 0.975])
    eff, share = a.ess(a0)
    return dict(
        method=ext.NAMES[arm],
        slots=n,
        seed=seed,
        decision=verdict,
        budget_each=12288 * n,
        training_each=int(data["trial_ticks"][0]),
        warm_steps=warm,
        production_steps=8192,
        repeats=64,
        relative_flux=j.mean(),
        relative_lo95=ci[0],
        relative_hi95=ci[1],
        relative_sd=j.std(ddof=1),
        eff_reps=eff,
        share=share,
        eff_roots=a.ess(anc)[0],
        final_roots=data["final_roots"].mean(),
        steady=steady,
        drift=drift,
        residual=err,
        reported_mfpt=ref["mfpt"] / j.mean() if verdict == "pass" else "",
        mfpt_lo=ref["mfpt"] / hi if verdict == "pass" else "",
        mfpt_hi=ref["mfpt"] / lo if verdict == "pass" else "",
    )


def calculate(dll, out, arm, n, seed):
    e.SEED = seed * 10000 + n
    start = TIME()
    model = e.model(6)
    history = []
    chunks = []
    anc = []
    for rep in range(64):
        v, d, r = one(dll, model, arm, rep)
        history.append(
            dict(
                rep=rep,
                **{
                    k: v[k]
                    for k in (
                        "weight",
                        "steps",
                        "trial_ticks",
                        "warm",
                        "final_roots",
                        "mass_error",
                        "bin_error",
                        "expected_error",
                    )
                },
                count_error=v.get("count_error", 0.0),
            )
        )
        chunks.append(d)
        anc.append(r)
    sim = TIME() - start
    save = TIME()
    p = out / f"{arm}-{n}-{seed}.parquet"
    tab = pa.table(
        {
            **{k: [r[k] for r in history] for k in history[0]},
            "chunks": np.array(chunks).tolist(),
            "roots": np.array(anc).tolist(),
        }
    )
    pq.write_table(tab, p, compression="zstd")
    check = pq.read_table(p, use_threads=False)
    if not check.equals(tab):
        raise ArithmeticError("archive mismatch")
    data = {k: np.asarray(v) for k, v in check.to_pydict().items()}
    disk = TIME() - save
    gate = TIME()
    result = decision(data, arm, n, seed)
    verify = TIME() - gate
    return dict(**result, simulation_s=sim, archive_s=disk, check_s=verify)


def worker(out, arm, n, confirm, start):
    e.N = n
    with tempfile.TemporaryDirectory(dir=HERE) as temp:
        before = TIME()
        dll = ext.compile_dll(temp)
        cc = TIME() - before
        for i, seed in enumerate((2026123005, 2026123006) if confirm else (2026123004,)):
            begin = TIME() if i else start
            result = calculate(dll, out, arm, n, seed)
            result["compile_s"] = cc if not i else 0.0
            table(out, f"{arm}-{n}-{seed}.csv", [result])
            result["elapsed_s"] = TIME() - begin
            print(json.dumps(result), flush=True)


def launch(out, arm, n, confirm):
    cmd = [
        sys.executable,
        "-B",
        str(Path(__file__).resolve()),
        "--out",
        str(out),
        "--worker",
        str(arm),
        str(n),
        str(int(confirm)),
    ]
    text = subprocess.check_output([*cmd, "--start", str(TIME())], text=True)
    result = [json.loads(line) for line in text.splitlines()]
    for r in result:
        print(r["method"], n, r["seed"], r["decision"], round(r["elapsed_s"], 3), flush=True)
    return result


def main(out):
    if e.digest(HERE / "PROTOCOL.md") != (HERE / "PROTOCOL.sha256").read_text().split()[0]:
        raise ValueError("budget protocol changed")
    start = TIME()
    out.mkdir(exist_ok=False, parents=True)
    results = []
    for i, n in enumerate(GRID):
        for j in range(3):
            results.extend(launch(out, ARMS[(i + j) % 3], n, False))
    table(out, "grid.csv", results)
    search = TIME() - start
    confirmed = []
    for arm in ARMS:
        passed = [
            r["slots"] for r in results if r["method"] == ext.NAMES[arm] and r["decision"] == "pass"
        ]
        if passed:
            confirmed.extend(launch(out, arm, min(passed), True))
    if confirmed:
        table(out, "confirm.csv", confirmed)
    receipt = dict(
        search_s=search,
        total_s=TIME() - start,
        source={
            k: e.digest(HERE / k)
            for k in (
                "campaign.py",
                "PROTOCOL.md",
                "../walk.c",
                "../extension/run.py",
                "../extension/strata.c",
                "../engine.py",
                "../analyze.py",
            )
        },
        files={p.name: e.digest(p) for p in sorted(out.iterdir())},
    )
    (out / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--worker", type=int, nargs=3)
    parser.add_argument("--start", type=float)
    opt = parser.parse_args()
    if not opt.out.resolve().is_relative_to(e.HERE):
        raise ValueError("outside C2")
    if opt.worker:
        worker(opt.out, *opt.worker, opt.start)
    else:
        main(opt.out)
