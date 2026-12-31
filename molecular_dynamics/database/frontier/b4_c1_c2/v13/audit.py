"""Five-ps stress test with original V6 geometric cutoffs and fresh launch seeds."""

import argparse
import subprocess
import sys
from pathlib import Path
from time import perf_counter

import hold as h
import numpy as np

import evaluate as e  # noqa: E402

r = h.r
RESULT = h.OUT.parent / "analysis"


def confirm(sequence, n):
    a = np.asarray(sequence, dtype=bool)
    hits = np.flatnonzero(np.convolve(a.astype(int), np.ones(n, dtype=int), "valid") == n)
    return None if not len(hits) else int(hits[0] + n)


def check(src, dest):
    assert __debug__
    wall = r.read(src / "wall.json")
    assert wall["ledger"] == r.digest(src / "ledger.json")
    assert wall["code"] == r.digest(h.HERE / "hold.py")
    assert (
        wall["protocol"]
        == r.digest(h.HERE / "PROTOCOL.md")
        == (h.HERE / "protocol.sha256").read_text().split()[0]
    )
    log = r.read(src / "ledger.json")
    assert log["sources"] == {a: h.verify(a) for a in h.ARMS}
    assert log["platform"] == r.read(r.OUT / "direct.json")["platform"]
    assert [(rec["arm"], rec["rep"]) for rec in log["rows"]] == h.ORDER
    with np.load(r.OUT / "initial.npz") as data:
        ca = data["ca"]
        sign_ids = e.chirality_indices(r.OUT / "initial.pdb")
        expected = e.signs(data["x"], sign_ids)
        geo = e.Geometry(data["x"][ca], e.ca_structure(r.HERE / "input/1AKE.pdb"))
    frames, summary = [], []
    for j, rec in enumerate(log["rows"]):
        assert (rec["velocity"], rec["bath"]) == (510001 + j, 610001 + j)
        a = rec["arm"]
        base, name = h.source(a)
        with np.load(base / name) as d:
            start = d["initial"]
        path = src / rec["file"]
        assert r.digest(path) == rec["sha"]
        with np.load(path) as d:
            assert d["frames"].shape == (50, 214, 3) and d["energy"].shape == (50,)
            assert all(np.isfinite(d[k]).all() for k in d.files)
            np.testing.assert_array_equal(d["last"][ca], d["frames"][-1])
            flips = max(int(np.sum(e.signs(x, sign_ids) != expected)) for x in (start, d["last"]))
            stats = [
                dict(arm=a, rep=rec["rep"], time_fs=100 * (i + 1), **geo.measure(x))
                for i, x in enumerate(d["frames"])
            ]
        frames.extend(stats)
        closed = [s["closed"] for s in stats]
        first = confirm(closed, 3)
        summary.append(
            dict(
                arm=a,
                rep=rec["rep"],
                stereo=flips,
                initial_closed=geo.measure(start[ca])["closed"],
                frames_closed=sum(closed),
                first_confirm_fs=100 * first if first else None,
                end3=all(closed[-3:]),
                end10=all(closed[-10:]) and flips == 0,
                contacts_last10=float(np.mean([s["contact"] for s in stats[-10:]])),
                rmsd_to_target_last10_nm=float(np.mean([s["rms_to_b_nm"] for s in stats[-10:]])),
            )
        )
    dest.mkdir(parents=True)
    e.table(dest / "frames.csv", frames)
    e.table(dest / "shots.csv", summary)
    r.dump(
        dest / "counts.json",
        {
            a: {
                k: sum(bool(z[k]) for z in summary if z["arm"] == a)
                for k in ["end3", "end10", "first_confirm_fs", "stereo"]
            }
            for a in h.ARMS
        },
    )


def evaluate(src, dest, previous):
    t = perf_counter()
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(h.HERE / "audit.py"),
            "--src",
            str(src),
            "--dest",
            str(dest),
            "--worker",
        ],
        check=True,
    )
    audit = perf_counter() - t
    if previous:
        audit = r.read(previous / "decision.json")["audit_s"]
    cold = r.read(src / "wall.json")["cold"]
    records = r.read(src / "ledger.json")["rows"]
    fixed = cold - sum(row["seconds"] for row in records)
    assert fixed > 0
    counts = r.read(dest / "counts.json")
    for a in h.ARMS:
        cost = fixed + audit + sum(z["seconds"] for z in records if z["arm"] == a)
        if a == "direct":
            old = r.read(r.OUT.parent / "Analysis/decision.json")["direct"]["cost_s"]
        else:
            old = r.read(h.PREVIOUS / (a + "-analysis") / "total.json")["all_s"]
        counts[a].update(
            preserved=counts[a]["end10"] == 3, additional_s=cost, previous_s=old, total_s=cost + old
        )
    decision = dict(
        fixed_s=fixed, audit_s=audit, arms=counts, quality_matched_ratio=None, supports_100x=False
    )
    r.dump(dest / "decision.json", decision)
    print(decision)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--src", type=Path, default=h.OUT)
    cli.add_argument("--dest", type=Path, default=RESULT)
    cli.add_argument("--worker", action="store_true")
    cli.add_argument("--previous", type=Path)
    p = cli.parse_args()
    if p.worker:
        check(p.src, p.dest)
    else:
        evaluate(p.src, p.dest, p.previous)
