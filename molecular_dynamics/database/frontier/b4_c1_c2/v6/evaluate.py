"""Post-propagation structure-only evaluation of all accepted and rejected AdK paths."""

import argparse
import csv
import subprocess
import sys
from pathlib import Path
from time import perf_counter

import generate as g
import numpy as np
import run as r


def ca_structure(path):
    return (
        np.array(
            [
                [float(l[i : i + 8]) for i in (30, 38, 46)]
                for l in path.read_text().splitlines()
                if l.startswith("ATOM") and l[12:16].strip() == "CA"
            ]
        )
        / 10
    )


def align(x, a):
    u = x[g.CORE].mean(0)
    v = a[g.CORE].mean(0)
    left, _, right = np.linalg.svd((x[g.CORE] - u).T @ (a[g.CORE] - v))
    left[:, -1] *= np.linalg.det(left @ right)
    return (x - u) @ (left @ right) + v


def rms(x):
    return float(np.sqrt(np.sum(x * x, axis=1).mean()))


def chirality_indices(topology):
    names = {}
    for i, line in enumerate(l for l in topology.read_text().splitlines() if l.startswith("ATOM")):
        names.setdefault(int(line[22:26]), {})[line[12:16].strip()] = i
    return np.array([[v[k] for k in ("CA", "N", "C", "CB")] for v in names.values() if "CB" in v])


def signs(x, indices):
    points = x[indices]
    return np.sign(np.linalg.det(points[:, 1:] - points[:, :1]))


class Geometry:
    def __init__(self, a, b):
        self.a = a
        self.b = align(b, a)
        self.i, self.j = np.triu_indices(214, 4)
        domain = g.NMP.astype(int) + 2 * g.LID
        self.mask = (
            (domain[self.i] != domain[self.j]) & (self.d(a) >= 1.05) & (self.d(self.b) <= 0.8)
        )
        if self.mask.sum() == 0:
            raise ValueError("no signature contacts")

    def d(self, x):
        return np.linalg.norm(x[self.i] - x[self.j], axis=1)

    def measure(self, x):
        y = align(x, self.a)
        result = {}
        ok = True
        for name, mask in [("lid", g.LID), ("nmp", g.NMP)]:
            delta = (self.b - self.a)[mask]
            prog = float(np.sum((y - self.a)[mask] * delta) / np.sum(delta**2))
            rel = rms((y - self.b)[mask]) / rms(delta)
            result[name] = prog
            result[name + "_remaining"] = rel
            ok = ok and prog >= 0.65 and rel <= 0.55
        d = self.d(y)
        dist = np.linalg.norm(np.diff(y, axis=0), axis=1)
        recovery = float(np.mean(d[self.mask] <= 0.85))
        core = rms((y - self.a)[g.CORE])
        valid = bool(core <= 0.25 and dist.min() >= 0.26 and dist.max() <= 0.43 and d.min() >= 0.30)
        return dict(
            **result,
            contact=recovery,
            core_nm=core,
            rms_to_b_nm=rms(y - self.b),
            structural=valid,
            closed=bool(ok and valid and recovery >= 0.40),
        )


def table(dest, rows):
    with dest.open("x") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def ordered(series):
    return bool((np.diff(np.asarray(series), axis=0) >= -0.10).all())


def assess(src, dest, arm):
    assert __debug__
    wall = r.read(src / "wall.json")
    for name, h in wall["files"].items():
        assert r.digest(src / name) == h, name
    for name, h in r.read(src / "freeze.json").items():
        assert r.digest(r.HERE / name) == h
    for line in (r.HERE / "protocol.sha256").read_text().splitlines():
        h, name = line.split("  ")
        assert r.digest(r.HERE / name) == h
    with np.load(src / "initial.npz") as d:
        x, ca, owner = d["x"], d["ca"], d["owner"]
    start = x[ca]
    np.testing.assert_allclose(start, ca_structure(r.HERE / "input/4AKE.pdb"), atol=1e-9)
    geo = Geometry(start, ca_structure(r.HERE / "input/1AKE.pdb"))
    groups = chirality_indices(src / "initial.pdb")
    sign = signs(x, groups)
    assert len(sign) >= 180 and np.min(np.abs(sign)) > 0
    candidates = []
    if arm == "jump":
        with np.load(src / "proposals.npz") as p:
            curves = p["curves"]
            np.testing.assert_allclose(g.paths(start), curves, atol=1e-8, rtol=1e-8)
            scores = np.array([g.score(v) for v in curves])
            np.testing.assert_allclose(p["scores"], scores, atol=1e-10)
            chosen, q = g.lottery(scores)
            np.testing.assert_array_equal(chosen, p["chosen"])
            np.testing.assert_allclose(q, p["probability"])
            for i, c in enumerate(curves):
                y = g.lift(start, c[-1], x, owner)
                np.testing.assert_allclose(y[ca], c[-1], atol=1e-10)
                np.testing.assert_array_equal(signs(y, groups), sign)
                candidates.append(
                    dict(
                        path=i,
                        group=g.GROUPS[i // 4],
                        probability=q[i],
                        selected=i in chosen,
                        **geo.measure(c[-1]),
                    )
                )
        table(dest / "raw.csv", candidates)
        plan = [
            (int(k), n, j) for k in chosen for n in (5, 11, 16) for j in range(2 if n == 16 else 1)
        ]
    else:
        plan = [(-1, 0, i) for i in range(3)]
    log = r.read(src / (arm + ".json"))
    assert log["system"] == r.read(src / "setup.json")["system"]
    assert [(a["path"], a["node"], a["replica"]) for a in log["rows"]] == plan
    assert sum(a["steps"] for a in log["rows"]) == 3000
    frames, summary = [], []
    starts = {}
    for i, row in enumerate(log["rows"]):
        path = src / row["file"]
        assert r.digest(path) == row["sha"] and row["velocity_seed"] == i + (
            14501 if arm == "jump" else 42301
        )
        with np.load(path) as d:
            assert d["ca_frames"].shape == ((20 if arm == "direct" else 5), 214, 3)
            assert d["initial"].shape == d["final"].shape == x.shape
            assert all(np.isfinite(d[k]).all() for k in d.files)
            assert row["final_energy"] == d["potential"][-1] and np.isfinite(row["initial_energy"])
            np.testing.assert_array_equal(d["final"][ca], d["ca_frames"][-1])
            label = plan[i][:2]
            np.testing.assert_array_equal(d["initial"], starts.setdefault(label, d["initial"]))
            flips = max(int(np.sum(signs(d[k], groups) != sign)) for k in ("initial", "final"))
            f = [
                dict(shot=i, t_fs=100 * (j + 1), **geo.measure(y))
                for j, y in enumerate(d["ca_frames"])
            ]
        frames.extend(f)
        last = f[-3:]
        first = next(
            (f[j]["t_fs"] for j in range(2, len(f)) if all(v["closed"] for v in f[j - 2 : j + 1])),
            None,
        )
        summary.append(
            dict(
                shot=i,
                path=row["path"],
                node=row["node"],
                replica=row["replica"],
                first_fs=first,
                closed=all(v["closed"] for v in last),
                physical=all(v["structural"] for v in last),
                stereo_flips=flips,
                **{
                    k: float(np.mean([v[k] for v in last]))
                    for k in (
                        "lid",
                        "nmp",
                        "lid_remaining",
                        "nmp_remaining",
                        "contact",
                        "rms_to_b_nm",
                    )
                },
            )
        )
    table(dest / (arm + "-shots.csv"), summary)
    table(dest / (arm + "-frames.csv"), frames)
    result = dict(
        n=len(summary),
        n_contacts=int(geo.mask.sum()),
        ab_nm=rms(start - geo.b),
        closed=sum(v["closed"] for v in summary),
        first=sum(v["first_fs"] is not None for v in summary),
        stereo_alerts=sum(v["stereo_flips"] > 0 for v in summary),
    )
    if arm == "jump":
        paths = []
        for i in chosen:
            nodes = [s for s in summary if s["path"] == i]
            assert len(nodes) == 4
            end = all(k["closed"] for k in nodes[2:])
            mono = all(
                ordered([[0.0, 0.0]] + [[s["lid"], s["nmp"]] for s in nodes[:2] + [e]])
                for e in nodes[2:]
            )
            physical = all(s["physical"] and not s["stereo_flips"] for s in nodes)
            paths.append(
                dict(
                    path=int(i),
                    endpoint=end,
                    ordered=mono,
                    quality=physical,
                    eligible=bool(end and mono and physical),
                    design_weight=1 / (4 * q[i]),
                )
            )
        table(dest / "paths.csv", paths)
        result.update(
            raw_hits=sum(v["closed"] for v in candidates),
            repeat_end=sum(p["endpoint"] for p in paths),
            eligible=sum(p["eligible"] for p in paths),
            estimate=sum(v["eligible"] * v["design_weight"] for v in paths) / 3,
        )
    r.dump(dest / (arm + ".json"), result)


def evaluate(src, dest, prior=None):
    dest.mkdir(parents=True)
    elapsed = r.read(src / "wall.json")["elapsed"]
    res = {}
    for arm in ("direct", "jump"):
        tick = perf_counter()
        subprocess.run(
            [
                sys.executable,
                "-B",
                str(r.HERE / "evaluate.py"),
                "--src",
                str(src),
                "--dest",
                str(dest),
                "--arm",
                arm,
            ],
            check=True,
        )
        audit = perf_counter() - tick
        if prior:
            audit = r.read(prior / "decision.json")[arm]["audit_s"]
        cost = elapsed["prepare"] + elapsed[arm] + audit
        res[arm] = dict(**r.read(dest / (arm + ".json")), audit_s=audit, cost_s=cost)
    # A single round cannot put a lower confidence bound on a speedup.
    res.update(
        time_ratio=res["direct"]["cost_s"] / res["jump"]["cost_s"],
        quality_matched_ratio=None,
        supports_100x=False,
        program=r.digest(r.HERE / "evaluate.py"),
    )
    r.dump(dest / "decision.json", res)
    print(res)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--src", type=Path, default=r.OUT)
    p.add_argument("--dest", type=Path, default=r.OUT.parent / "Analysis")
    p.add_argument("--replay-times", type=Path)
    p.add_argument("--arm", choices=["direct", "jump"])
    a = p.parse_args()
    if a.arm:
        assess(a.src, a.dest, a.arm)
    else:
        evaluate(a.src, a.dest, a.replay_times)
