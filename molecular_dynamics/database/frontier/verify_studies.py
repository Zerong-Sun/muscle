"""Verify frozen artifacts, recompute decisions, optionally repeat every experiment."""

import argparse
import importlib
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from study import BASE, digest, read


def repeat(track, archive):
    mod = importlib.import_module(track + ".v1.run")
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        mod.predict(out)
        mod.score(out)
        assert {p.name for p in out.iterdir()} == {
            p.name for p in archive.iterdir() if p.suffix != ".json"
        }
        for p in sorted(out.iterdir()):
            if p.suffix == ".zip":
                assert digest(p) == digest(archive / p.name)
                continue
            for x, y in zip(read(p), read(archive / p.name), strict=True):
                assert x.keys() == y.keys()
                for k in x:
                    if k in (
                        "decision_s",
                        "fit_s",
                        "elapsed_s",
                        "read_fit_s",
                        "encode_s",
                        "cpu_s",
                        "batch_s",
                        "wall_s",
                        "wall_delta",
                        "cpu_delta",
                    ) and not (track == "d2" and k in ("cpu_s", "wall_s")):
                        continue
                    if x.get("metric", "").startswith(("wall", "cpu")) and k in [
                        "mean",
                        "lo",
                        "hi",
                        "upper3",
                        "upper4",
                    ]:
                        continue
                    assert x[k] == y[k], (p.name, k, x[k], y[k])
    print(track, "replay matched, excluding timings")


def check(track):
    archive = BASE / track / "v1/results/2026-12-30" / ("r02" if track == "d2" else "r01")
    subprocess.run(
        [sys.executable, str(BASE / "study.py"), track, "verify", archive.name], check=True
    )
    if track == "d2":
        m = read(archive.parent / "matched.csv")
        assert len(m) == 1080 and all(float(r["used_s"]) <= float(r["cap_s"]) for r in m)
        assert {r["case"] for r in m if int(r["positive"])} == {"a05"}
        assert len(read(archive / "allocation.csv")) == 4320
        assert {r["case"] for r in read(archive / "cases.csv") if r["alert"] == "1"} == {"a05"}
    if track == "d3":
        models = read(archive / "models.csv")
        assert len(models) == 384 and all(float(r["charged_s"]) <= int(r["cap"]) for r in models)
        curve = read(archive / "curve.csv")
        for k in {(r["cap"], r["arm"]) for r in curve}:
            upper = [float(r["upper3"]) for r in curve if (r["cap"], r["arm"]) == k]
            assert len(upper) == 3 and (max(upper) > 0 or min(upper) == max(upper) == 0)
        assert len(read(archive.parent / "domains.csv")) == 288
    if track == "d4":
        rows = read(archive / "parents.csv")
        g = [r for r in rows if r["method"] == "dynamic"]
        assert sum(int(r["n"]) for r in g) == 24 and sum(int(r["changed"]) for r in g) == 0
        assert sum(int(r["batches"]) for r in g) == 15
        old = read(BASE.parents[2] / "evaluations/2026-12-26/alkali_dynamic/expected.csv")
        for r in rows:
            match = next(v for v in old if v["mode"] == "heldout" and v["protein"] == r["protein"])
            assert abs(float(match[r["method"]]) - float(r["mid"])) < 1e-9
    if track == "e2":
        for r in read(archive / "acceptance.csv"):
            if r["arm"] == "strict":
                assert sum(int(r[f"prefix{i}"]) for i in range(5)) == int(r["blocks"])
        curve = read(archive / "cost_curve.csv")
        for m in ["harmonic", "double"]:
            for d in ["1", "4", "16"]:
                for arm in ["strict", "end_only"]:
                    g = {
                        r["metric"]: r
                        for r in curve
                        if (r["model"], r["dim"], r["arm"]) == (m, d, arm)
                    }
                    assert (
                        max(float(g[k]["upper3"]) for k in ["joint_tv", "lag4", "first_ks"]) < 0.05
                    ) == (arm == "strict")
                    if arm == "strict":
                        assert float(g["wall_delta"]["lo"]) > 0
    if track == "e3":
        limits = dict(ks=0.02, tail_error=0.02, right_error=0.02, relative_mean=0.05)
        for r in read(archive / "summary.csv"):
            if r["metric"] in limits:
                assert (float(r["upper4"]) <= limits[r["metric"]]) == (
                    r["model"] == "mix" or r["k"] == "1"
                )
        assert [r["allowed"] for r in read(archive / "diagnostics.csv")] == ["1", "0"]
    if track == "e4":
        g = [r for r in read(archive / "roundtrip.csv") if r["mode"] == "windows"]
        assert sum(int(r["event_count"]) for r in g) == 47
        assert all(r["exact"] == "1" and r["reference_gap_ps"] == r["max_gap_ps"] for r in g)
        forces = read(archive / "force.csv")
        assert len(forces) == 18
        for r in forces:
            assert (float(r["max_df"]) <= 1e-7 and float(r["abs_dE"]) <= 1e-6) == (
                r["mode"] == "xor"
            )
        rounded = [r for r in forces if r["mode"] == "rounded"]
        err = np.sqrt(
            sum(float(r["sqerr"]) for r in rounded) / sum(float(r["sqref"]) for r in rounded)
        )
        assert round(err * 100, 3) == 5.119
    return archive


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--repeat", action="store_true")
    parser.add_argument("tracks", nargs="*")
    args = parser.parse_args()
    for track in args.tracks or "d2 d3 d4 e2 e3 e4".split():
        archive = check(track)
        if args.repeat:
            repeat(track, archive)
