"""Replay all frozen runs offline and separate distance, direction and moving-site failures."""

import json
import shutil
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np
from catalog import HERE, B, digest, table, write
from trial import checked, main

sys.path.insert(0, str(B / "v1"))
from exam.judge import judge, squared_errors
from readback import decode

D = HERE / "results/2026-12-31/01-blind"


def replay():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        shutil.copyfile(D / "receipts.json", root / "receipts.json")
        for m in checked():
            shutil.copytree(
                D / m,
                root / m,
                ignore=shutil.ignore_patterns("scores", "diagnostic", "frontier.csv"),
            )
        main("score", HERE / "exam", root)
        for m in checked():
            for p in (root / m).rglob("*.csv"):
                assert digest(p) == digest(D / p.relative_to(root))
    print("Original scores and all CSV files verified.")


def errors(a, b, y):
    d = squared_errors(a[None], b)[0]
    delta = squared_errors(y, b)
    m = d >= 0.15**2
    rb = np.sqrt(delta.mean(1))
    ratio = np.sqrt(delta[:, m].mean(1) / d[m].mean())
    ra = np.sqrt(squared_errors(y, a).mean(1))
    return rb, ratio, ra


def audit(out):
    out.mkdir(exist_ok=False)
    bycase, fail, totals = [], [], []
    for meth in checked():
        folder = D / meth
        cfg = json.loads((folder / "freeze.json").read_text())
        trials = table(folder / "scores/discoveries.csv")
        rounds = defaultdict(list)
        for h in table(folder / "rounds.csv"):
            rounds[h["run"]].append(h)
        assert len(trials) == len(rounds) == 150
        for rec in table(HERE / "exam/cases.csv"):
            case = rec["case"]
            label = rec["label"]
            a = np.load(HERE / "exam/public" / (case + ".npy"))
            b = np.load(HERE / "exam/sealed" / (case + ".npy"))
            assert digest(HERE / "exam/sealed" / (rec["pdb"] + ".pdb")) == rec["sha"]
            kind, test, _ = judge(case, np.stack([a, b]))
            assert kind == label and test.tolist() == [kind == "control", True]
            part = [r for r in trials if r["case"] == case]
            assert len(part) == 30
            tag = dict(method=meth, case=case, kind=kind)
            sums = {
                k: sum(int(r[k] or 0) for r in part)
                for k in (
                    "nominated",
                    "both_pass",
                    "rejected",
                    "unassigned",
                    "confirmed",
                    "alert",
                    "exposure_steps",
                )
            }
            bycase.append(
                dict(
                    **tag,
                    **sums,
                    runs=len(part),
                    no_nomination=sum(int(r["nominated"]) == 0 for r in part),
                    cpu_s=sum(float(r["cpu_s"]) for r in part),
                    wall_s=sum(float(r["wall_s"]) for r in part),
                )
            )
            if kind == "control":
                continue
            generated, explored = {}, []
            for r in part:
                _, x, n, pool, _, _ = decode(folder, HERE / "exam/public", rounds[r["run"]])
                if len(pool):
                    assert np.array_equal(generated.setdefault(r["seed"], pool), pool)
                explored.append(x[[j for j in range(32) if j % 8 < 4]].reshape(-1, *a.shape))
            assert len(generated) == 6
            for scope, y in [
                ("raw", np.concatenate(list(generated.values())).astype(float)),
                ("exploration", np.concatenate(explored)),
            ]:
                rb, ratio, ra = errors(a, b, y)
                close = rb <= 0.14
                better = close & (rb < ra)
                ok = better & (ratio <= 0.6)
                assert np.array_equal(ok, judge(case, y)[1])
                fail.append(
                    dict(
                        **tag,
                        scope=scope,
                        n=len(y),
                        within_radius=close.sum(),
                        closer_than_A=better.sum(),
                        complete=ok.sum(),
                        nearest_nm=rb.min(),
                        best_ratio_among_closer=ratio[better].min() if better.any() else "",
                    )
                )
        costs = table(folder / "costs.csv")
        assert len(costs) == 150 and all(int(r["steps"]) == 5120 for r in costs)
        totals.append(
            dict(
                method=meth,
                runs=len(costs),
                steps=sum(int(r["steps"]) for r in costs),
                cpu_s=sum(float(r["cpu_s"]) for r in costs),
                wall_s=cfg["wall_s"],
                **{
                    k: sum(x[k] for x in bycase if x["method"] == meth)
                    for k in (
                        "no_nomination",
                        "nominated",
                        "both_pass",
                        "rejected",
                        "unassigned",
                        "confirmed",
                        "alert",
                    )
                },
            )
        )
    write(out / "cases.csv", bycase)
    write(out / "failures.csv", fail)
    write(out / "methods.csv", totals)


if __name__ == "__main__":
    replay()
    audit(Path(sys.argv[1]))
