"""Prospective increment estimator on new velocity draws. GPU needed only for production."""

import argparse
import itertools
import json
import os
import subprocess
import sys
from pathlib import Path
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from molecular_dynamics.database.frontier.b4_c1_c2.v1 import study as s  # noqa: E402
from molecular_dynamics.database.frontier.b4_c1_c2.v1.run import propagate  # noqa: E402

ROOT = 2026123097
ARMS = {"ref": 8, "direct": 1, "joint": 1}
ORDER = [(a, b) for b in range(3) for a in (list(ARMS)[b:] + list(ARMS)[:b])]
DEFAULT = HERE / "results/2026-12-30/V4"


def require(valid, label):
    if not valid:
        raise ValueError(label)


def read(p):
    return json.loads(p.read_text())


def freeze():
    require(
        s.digest(HERE / "PROTOCOL.md") == (HERE / "protocol.sha256").read_text().split()[0],
        "protocol changed",
    )
    return dict(
        seed=ROOT,
        sources=s.check_sources(),
        arms=ARMS,
        files={
            f: s.digest(HERE / f)
            for f in [
                "PROTOCOL.md",
                "experiment.py",
                "../v1/study.py",
                "../v1/run.py",
                "../../c5/v1/physical/physics.py",
                "../../c5/v1/physical/common.py",
            ]
        },
    )


def seed(arm, pair, phase, j):
    seq = np.random.SeedSequence([ROOT, list(ARMS).index(arm), pair, phase, j])
    return int(seq.generate_state(1, dtype=np.uint64)[0])


def select(arm, pair, h):
    if arm != "joint":
        return np.arange(len(h)), np.full(len(h), 1 / len(h))
    preferred = int(np.argmax(h[:, 10]))
    pick = np.random.default_rng(seed(arm, pair, 1, 0)).random() < 0.6
    return np.array([preferred if pick else 1 - preferred]), np.array(
        [0.5 / (0.6 if pick else 0.4)]
    )


def noise(arm, pair, j, ca, unit, sigma):
    rng = np.random.default_rng(seed(arm, pair, 2, j))
    shift = 0.5 if arm == "joint" and rng.random() < 0.5 else 0.0
    z = rng.standard_normal((len(sigma), 3))
    z[ca] += unit * shift
    projection = float(np.sum(unit * z[ca]))
    ratio = 2 * np.exp(-np.logaddexp(0, 0.5 * projection - 0.125)) if arm == "joint" else 1.0
    return z * sigma[:, None], (shift, projection, ratio)


def baseline(prefix, ref):
    y, _ = s.observables(prefix, ref)
    return np.column_stack([y[:, :5], np.repeat(y[:, 4:5], 5, axis=1), y[:, 5:]])


def aggregate(h, parents, weights, complete):
    return h.mean(0) + weights @ (complete - h[parents])


def reconstruct(file, arm, pair, ca, ref, sigma):
    n = 2 * ARMS[arm]
    m = 1 if arm == "joint" else n
    with np.load(file, allow_pickle=False) as data:
        x = {k: data[k] for k in data.files}
    require(all(np.isfinite(a).all() for a in x.values()), "finite")
    prefix, suffix = x["prefix"], x["suffix"]
    require(
        prefix.shape == (n, 5, 35, 3)
        and suffix.shape == (m, 5, 35, 3)
        and x["energies"].shape == (n + m,),
        "coverage",
    )
    require(
        list(x["seeds"])
        == [seed(arm, pair, k, i) for k, count in [(0, n), (2, m)] for i in range(count)],
        "seed",
    )
    h = baseline(prefix, ref)
    parents, pw = select(arm, pair, h)
    np.testing.assert_array_equal(parents, x["parents"])
    np.testing.assert_allclose(pw, x["pw"], atol=1e-13, rtol=0)
    for j, parent in enumerate(parents):
        direction = s.direction(prefix[parent, -1], ref, sigma[ca])
        _, info = noise(arm, pair, j, ca, direction, sigma)
        np.testing.assert_allclose(info, x["info"][j], rtol=0, atol=1e-10)
    full, _ = s.observables(np.concatenate([prefix[parents], suffix], axis=1), ref)
    w = pw * x["info"][:, 2]
    standard = w @ full
    answer = aggregate(h, parents, w, full)
    if arm != "joint":
        np.testing.assert_allclose(answer, standard, atol=1e-12, rtol=0)
    return answer, standard, np.bincount(parents, weights=w, minlength=n)


def worker(out, arm, block):
    begin = perf_counter()
    import openmm

    from molecular_dynamics.database.frontier.c5.v1.physical.physics import (
        Context,
        maxwell,
        templates,
    )

    out.mkdir()
    meta = freeze()
    start, mass = s.anchors()
    ca = s.ca_index()
    ref = start[ca]
    sigma = np.sqrt(0.00831446261815324 * 300 / mass)
    with np.load(s.RAW / "baths.npz") as d:
        water = d["water0"], d["water1"]
    gpu = Context(templates()[0])
    system = read(s.RAW / "models.json")["systems"]["explicit"]
    require(gpu.system_hash == system["system_hash"] and gpu.info == system["properties"], "model")
    np.testing.assert_array_equal(mass, gpu.mass)
    prepared = perf_counter()
    ledger = []
    for pair in range(block, 48, 3):
        t = perf_counter()
        roots = []
        seeds = []
        for i in range(2 * ARMS[arm]):
            x = start.copy()
            x[584:] = water[i // ARMS[arm]][pair]
            seeds.append(seed(arm, pair, 0, i))
            roots.append(propagate(gpu, x, maxwell(mass, seeds[-1])))
        prefix = np.stack([r[0] for r in roots])
        first = perf_counter()
        parents, pw = select(arm, pair, baseline(prefix, ref))
        selected = perf_counter()
        tails, info = [], []
        for j, parent in enumerate(parents):
            _, x, v, _ = roots[parent]
            direction = s.direction(x[ca], ref, sigma[ca])
            seeds.append(seed(arm, pair, 2, j))
            z, factors = noise(arm, pair, j, ca, direction, sigma)
            tails.append(propagate(gpu, x, 0.8 * v + 0.6 * z))
            info.append(factors)
        last = perf_counter()
        file = out / f"{pair:02d}.npz"
        with file.open("xb") as stream:
            np.savez_compressed(
                stream,
                seeds=np.array(seeds, dtype=np.uint64),
                prefix=prefix,
                suffix=[r[0] for r in tails],
                info=info,
                pw=pw,
                parents=parents,
                energies=[r[3] for r in roots + tails],
            )
        scores, _, _ = reconstruct(file, arm, pair, ca, ref, sigma)
        ledger.append(
            dict(
                pair=pair,
                sha=s.digest(file),
                scores=scores.tolist(),
                prefix_s=first - t,
                select_s=selected - first,
                correct_tail_s=last - selected,
                io_s=perf_counter() - last,
            )
        )
        print(arm, pair, round(perf_counter() - begin, 2), flush=True)
    s.save_json(
        out / "ledger.json",
        dict(
            freeze=meta,
            setup_s=prepared - begin,
            system=system["system_hash"],
            openmm=openmm.__version__,
            device=gpu.info,
            pairs=ledger,
        ),
    )


def production(out):
    require(not os.getenv("OPENMM_PLUGIN_DIR"), "use stock OpenMM")
    out.mkdir(parents=True)
    s.save_json(out / "freeze.json", freeze())
    wall = []
    for arm, block in ORDER:
        path = out / f"{arm}-{block}"
        start = perf_counter()
        subprocess.run(
            [
                sys.executable,
                "-B",
                str(HERE / "experiment.py"),
                "worker",
                "--src",
                str(path),
                "--arm",
                arm,
                "--block",
                str(block),
            ],
            check=True,
        )
        duration = perf_counter() - start
        wall.append(
            dict(arm=arm, block=block, cold_s=duration, ledger=s.digest(path / "ledger.json"))
        )
        s.save_json(path / "time.json", wall[-1])
    s.save_json(out / "wall.json", wall)


def quality(delta, w):
    f = float(w.mean() ** 2 / np.mean(w**2))
    peak = float(w.max() / w.mean())
    q = float(np.quantile(np.max(np.abs(delta) / s.LIMITS, axis=1), 1 - 0.05 / 3))
    return dict(upper=q, ess=f, max_relative=peak, passes=q <= 1 and f >= 0.4 and peak <= 5)


def error(delta):
    return np.column_stack([np.max(np.abs(delta[:, :10]), axis=1), np.abs(delta[:, 10:12])])


def audit(out, dest):
    dest.mkdir(parents=True)
    require(read(out / "freeze.json") == freeze(), "freeze changed")
    wall = read(out / "wall.json")
    require([(r["arm"], r["block"]) for r in wall] == ORDER, "order")
    start, mass = s.anchors()
    ca = s.ca_index()
    sigma = np.sqrt(0.00831446261815324 * 300 / mass)
    system = read(s.RAW / "models.json")["systems"]["explicit"]
    values = {k: {} for k in ARMS}
    for row in wall:
        arm, b = row["arm"], row["block"]
        path = out / f"{arm}-{b}"
        require(
            row == read(path / "time.json")
            and row["cold_s"] > 0
            and row["ledger"] == s.digest(path / "ledger.json"),
            "ledger",
        )
        data = read(path / "ledger.json")
        require(
            data["freeze"] == freeze()
            and data["device"] == system["properties"]
            and data["system"] == system["system_hash"],
            "setup",
        )
        require([r["pair"] for r in data["pairs"]] == list(range(b, 48, 3)), "pairing")
        for record in data["pairs"]:
            i = record["pair"]
            file = path / f"{i:02d}.npz"
            require(s.digest(file) == record["sha"], "archive")
            v = reconstruct(file, arm, i, ca, start[ca], sigma)
            np.testing.assert_allclose(v[0], record["scores"], atol=1e-12, rtol=0)
            values[arm][i] = v
    draw = np.random.default_rng(ROOT).multinomial(48, np.ones(48) / 48, size=20000) / 48
    results, errors = {}, {}
    reference = np.stack([values["ref"][i][0] for i in range(48)])
    for arm in ARMS:
        y, y_raw, w = [np.stack(v) for v in zip(*(values[arm][i] for i in range(48)), strict=False)]
        delta = draw @ (y - reference)
        errors[arm] = error(delta)
        results[arm] = dict(
            point=y.mean(0).tolist(),
            raw=y_raw.mean(0).tolist(),
            error_ci=np.quantile(delta, [0.025, 0.975], axis=0).tolist(),
            raw_quality=quality(draw @ (y_raw - reference), w),
            quality=quality(delta, w),
            unresolved=float(1 - y[:, 9].mean()),
        )
        np.savetxt(
            dest / f"{arm}.csv",
            np.column_stack([np.arange(48), y, y_raw, w]),
            delimiter=",",
            header="pair,"
            + ",".join(
                f"{k}_{i}"
                for k, n in [("estimate", 13), ("raw", 13), ("weight", w.shape[1])]
                for i in range(n)
            ),
            comments="",
        )
    upper = np.quantile(errors["joint"] - errors["direct"], 1 - 0.05 / 3, axis=0)
    results["excess_error_upper"] = upper.tolist()
    results["strict"] = bool((upper <= 0).all())
    results["margin"] = bool((upper <= [0.03, 0.0005, 0.003]).all())
    s.save_json(dest / "scores.json", results)


def evaluate(src, dest, previous):
    start = perf_counter()
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(HERE / "experiment.py"),
            "audit",
            "--src",
            str(src),
            "--dest",
            str(dest),
        ],
        check=True,
    )
    time = perf_counter() - start
    if previous:
        time = read(previous / "decision.json")["audit_s"]
    results = read(dest / "scores.json")
    wall = read(src / "wall.json")
    times = {a: np.array([r["cold_s"] for r in wall if r["arm"] == a]) for a in ARMS}
    index = np.array(list(itertools.product(range(3), repeat=3)))
    bootstrap = {a: times[a][index].sum(axis=1) + time for a in ARMS}
    ratio = bootstrap["direct"] / bootstrap["joint"]
    costs = {a: float(t.sum() + (time if a != "ref" else 0)) for a, t in times.items()}
    ci = np.quantile(ratio, [0.025, 0.975]).tolist()
    ok = all(results[a]["quality"]["passes"] for a in ("direct", "joint")) and results["strict"]
    summary = dict(
        audit_s=time,
        costs_s=costs,
        ratio=costs["direct"] / costs["joint"],
        ci=ci,
        strict_quality=ok,
        supports_100x=ok and ci[0] >= 100,
    )
    s.save_json(dest / "decision.json", summary)
    print(summary)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=["run", "worker", "audit", "evaluate"])
    p.add_argument("--src", type=Path, default=DEFAULT)
    p.add_argument("--dest", type=Path, default=DEFAULT.parent / "Analysis")
    p.add_argument("--arm", choices=list(ARMS))
    p.add_argument("--block", type=int)
    p.add_argument("--replay-times", type=Path)
    a = p.parse_args()
    if a.mode == "run":
        production(a.src)
    elif a.mode == "worker":
        worker(a.src, a.arm, a.block)
    elif a.mode == "audit":
        audit(a.src, a.dest)
    else:
        evaluate(a.src, a.dest, a.replay_times)
