"""Independent frozen rotations of saved B1 frames. All clocks remain local."""

import csv
import json
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import score as s  # noqa: E402

ROOT = s.INTERNAL.parent
SRC = s.HERE / "results/2026-12-29/B1-PHY-01"
REVIEW = SRC.with_name("B1-PHY-review")


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def locked():
    path = HERE / "frozen.json"
    s.f.require(s.digest(path) == path.with_suffix(".sha256").read_text().split()[0], "freeze")
    rot = np.array([r["matrix"] for r in s.read(path)["rotations"]])
    s.f.require(
        rot.shape == (8, 3, 3)
        and np.allclose(rot.transpose(0, 2, 1) @ rot, np.eye(3))
        and np.allclose(np.linalg.det(rot), 1),
        "improper rotation",
    )
    return rot


def rotate(x, r):
    xx = x.astype(float)
    c = xx.mean(1, keepdims=True)
    return ((xx - c) @ r + c).astype(np.float32)


def evaluate(x, top, models, area):
    values, _ = s.f.geometry(x * 10, top, area)
    v = np.rint(values * s.f.scales()) / s.f.scales()
    return np.stack(
        [a @ m["weight"] + m["offset"] for a, m in zip(np.split(v, 24), models, strict=True)]
    )


def maxerr(x):
    return float(np.max(np.abs(x)))


def run(dest):
    stamp = datetime.now().astimezone().isoformat()
    t0, c0 = time.perf_counter(), time.process_time()
    rot = locked()
    upstream = s.read(REVIEW / "audit.json")
    inp = [
        s.HERE / "score.py",
        s.HERE / "inputs/starts.json",
        s.INTERNAL / "data/1kwgA03.pdb",
        s.V1 / "features.py",
        s.V1 / "protocol.json",
        s.SOURCE / "states.json",
    ] + [SRC / f"arm{i:02d}.npz" for i in range(24)]
    for p in inp:
        s.f.require(s.digest(p) == upstream["sources"][str(p.relative_to(ROOT))], p.name)
    for name in ("frames.csv", "paired.csv", "arms.csv"):
        p = REVIEW / name
        s.f.require(s.digest(p) == upstream["outputs"][name], name)
        inp.append(p)
    inp.extend([REVIEW / "audit.json", HERE / "frozen.json", Path(__file__).resolve()])
    frozen = {str(p.relative_to(ROOT)): s.digest(p) for p in inp}
    dest.mkdir(parents=True, exist_ok=False)
    a = rows(REVIEW / "arms.csv")
    paired = rows(REVIEW / "paired.csv")
    ref = np.array([float(r["q"]) for r in rows(REVIEW / "frames.csv")]).reshape(24, 12)
    cfg = s.read(s.V1 / "protocol.json")["primary"]
    models = {r["case"]: r["model"] for r in s.read(s.SOURCE / "states.json")["cases"]}
    model = [models["1kwgA03_" + r["temp"] + "K"] for r in a]
    top = s.topology(
        s.read(s.HERE / "inputs/starts.json")["atoms"], s.INTERNAL / "data/1kwgA03.pdb"
    )
    arms = []
    for i in range(24):
        with np.load(SRC / f"arm{i:02d}.npz") as z:
            steps = z["steps"]
            s.f.require(
                steps.tolist() == [-100, *range(0, 501, 50)] and int(a[i]["index"]) == i, "order"
            )
            arms.append(z["protein_nm"])
    orig = np.concatenate(arms)
    summaries, decisions, trace = [], [], []
    for k, r in enumerate([None, *rot]):
        t, c = time.perf_counter(), time.process_time()
        x = orig if r is None else rotate(orig, r)
        q = np.stack([s.project(xx, top, m) for xx, m in zip(np.split(x, 24), model, strict=True)])
        area = s.f.exposure(s.md.Trajectory(x, top))
        batch = evaluate(x, top, model, area)
        if k == 0:
            base = area.copy()
            s.f.require(maxerr(q - ref) < 1e-10, "baseline")
        fixed = evaluate(x, top, model, base)
        counts = {}
        for name, values in [("arm", q), ("batch", batch), ("fixed", fixed)]:
            classification = [
                s.classify(v, int(record["side"]), steps, cfg)
                for v, record in zip(values, a, strict=True)
            ]
            for metric in ("uninterrupted", "terminal_core"):
                counts[name + "_" + metric] = sum(j[metric] for j in classification)
                counts[name + "_" + metric + "_flips"] = sum(
                    j[metric] != (row[metric] == "True")
                    for j, row in zip(classification, a, strict=True)
                )
            for p in paired:
                ix = [int(p[m]) for m in ("arm_a", "arm_b")]
                rec = dict(
                    rotation=k,
                    mode=name,
                    temp=p["temp"],
                    replica=p["replica"],
                    side=p["side"],
                    arm_a=ix[0],
                    arm_b=ix[1],
                )
                for key, metric in [
                    ("both_stayed", "uninterrupted"),
                    ("both_terminal_core", "terminal_core"),
                ]:
                    passed = all(classification[i][metric] for i in ix)
                    rec[key] = passed
                    rec[key + "_flip"] = passed != (p[key] == "True")
                    for suffix in ("", "_flip"):
                        key2 = name + "_" + key + suffix
                        counts[key2] = counts.get(key2, 0) + int(rec[key + suffix])
                decisions.append(rec)
        for i in range(24):
            for j, step in enumerate(steps):
                trace.append(
                    dict(
                        rotation=k,
                        arm=i,
                        step=step,
                        ps=step * 0.002,
                        q_reference=ref[i, j],
                        q_arm=q[i, j],
                        q_batch=batch[i, j],
                        q_fixed_sasa=fixed[i, j],
                    )
                )
        summary = dict(
            rotation=k,
            max_dq=maxerr(q - ref),
            max_batch_dq=maxerr(q - batch),
            max_sasa_dq=maxerr(batch - fixed),
            max_fixed_dq=maxerr(fixed - ref),
            max_residue_darea_nm2=maxerr(area - base),
            **counts,
            wall_s=time.perf_counter() - t,
            cpu_s=time.process_time() - c,
        )
        summaries.append(summary)
        print(
            k,
            summary["max_dq"],
            summary["max_batch_dq"],
            summary["arm_both_stayed"],
            summary["arm_both_terminal_core"],
            flush=True,
        )
    for name, data in [("frames", trace), ("decisions", decisions), ("summary", summaries)]:
        with (dest / f"{name}.csv").open("x", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(data)
    report = dict(
        start=stamp,
        inputs=frozen,
        outputs={p.name: s.digest(p) for p in dest.iterdir()},
        sasa_points=s.f.SPHERE_POINTS,
        mdtraj=s.md.__version__,
        numpy=np.__version__,
        python=sys.version,
        wall_s=time.perf_counter() - t0,
        cpu_s=time.process_time() - c0,
        new_gpu_hours=0,
        valid_time=False,
        valid_population=False,
        valid_force=False,
    )
    (dest / "audit.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
