"""Rebuild proposals from archived coordinates and freeze all model-local submissions."""

import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from search_atomic import ARMS, SEEDS, Model, angles, fmt, save_csv, sha, wells

HERE = Path(__file__).resolve().parent
START = HERE / "reference/public/start.pdb"


def read(p):
    with p.open(newline="") as f:
        return list(csv.DictReader(f))


def parse(s):
    return {tuple(map(int, p.split("/"))) for p in s.split("|") if p}


def verify(root, digest):
    if sha(root / "freeze.json") != digest:
        raise ValueError("wrong search receipt")
    meta = json.loads((root / "freeze.json").read_text())
    if (meta["input"], meta["code"], meta["plan"]) != (
        sha(START),
        sha(HERE / "search_atomic.py"),
        sha(HERE / "PLAN.md"),
    ):
        raise ValueError("stale sources")
    for name, v in meta["files"].items():
        if sha(root / name) != v:
            raise ValueError("changed " + name)
    return meta


def audit_trial(model, d):
    segments = read(d / "segments.csv")
    attempts = read(d / "challenges.csv")
    assert len(segments) == 18 and len(attempts) == 3
    with np.load(d / "trace.npz") as f:
        xyz = f["frames"].astype(float)
        initial = f["initial"]
        assert xyz.shape == (18, 10, 582, 3) and np.isfinite(f["energy"]).all()
    angles_all = []
    for j, row in enumerate(segments):
        valid, labels, _, ang = model.describe(xyz[j])
        assert int(row["valid"]) == valid and labels == parse(row["tail"]), (d, j, row, labels)
        assert int(row["segment"]) == j and int(row["slot"]) == j % 6
        angles_all.append(ang)
        parent = int(row["parent"])
        if parent < 0:
            assert int(row["root"]) == j
            if not row["injected"]:
                assert np.allclose(initial[j], model.x, atol=1e-6)
            else:
                states = wells(angles(initial[j], model.idx))
                moves = {
                    (int(s), int(t))
                    for s, t, u in zip(model.sites, states, model.initial, strict=True)
                    if u != t
                }
                assert moves == parse(row["injected"])
        else:
            assert parent < j and parent % 6 < 4 and row["root"] == segments[parent]["root"]
            assert np.allclose(initial[j], xyz[parent, -1], atol=1e-6)
        if j % 6 < 4:
            assert row["kind"] == "explore"
            assert (int(row["velocity_seed"]) == 0) == (parent >= 0)
        else:
            assert int(row["velocity_seed"]) > 0
    for r, a in enumerate(attempts):
        pair = segments[r * 6 + 4 : r * 6 + 6]
        k = int(a["center"])
        if k < 0:
            assert all(q["kind"] == "pad" for q in pair) and not a["nomination"] and not a["both"]
        else:
            assert k // 6 == r and k % 6 < 4 and a["nomination"] == segments[k]["tail"]
            assert all(int(q["parent"]) == k and q["kind"] == "verify" for q in pair)
            assert pair[0]["velocity_seed"] != pair[1]["velocity_seed"]
            assert parse(a["both"]) == set.intersection(
                *(parse(q["tail"]) for q in [segments[k]] + pair)
            )
    return segments, attempts, np.array(angles_all)


def submitted(seg, attempts):
    for a in attempts:
        k = int(a["center"])
        for key in sorted(parse(a["nomination"])):
            keep = key in parse(a["both"])
            other = [
                j
                for j, p in enumerate(seg)
                if p["kind"] == "explore"
                and p["root"] != seg[k]["root"]
                and key in parse(p["tail"])
            ]
            native = [j for j in other if not seg[int(seg[j]["root"])]["injected"]]
            both_native = bool(keep and native and not seg[int(seg[k]["root"])]["injected"])
            when = max(k, min(other)) // 6 + 1 if keep and other else 0
            yield dict(
                site=key[0],
                state=key[1],
                center=k,
                root=seg[k]["root"],
                round=k // 6 + 1,
                both=int(keep),
                other=" ".join(map(str, other)),
                submitted=int(bool(when)),
                confirmed_round=when or "",
                from_two_A=int(both_native),
                A_round=max(k, min(native)) // 6 + 1 if both_native else "",
            )


def collect(root, out, digest):
    verify(root, digest)
    m = Model(START, 8800321)
    trials = []
    details = []
    picked = defaultdict(list)
    pool_rows = []
    for seed in SEEDS:
        for arm in ARMS:
            trial = f"{arm}_{seed}"
            d = root / trial
            seg, attempts, ang = audit_trial(m, d)
            prefix = dict(trial=trial, arm=arm, seed=seed)
            records = [dict(**prefix, **q) for q in submitted(seg, attempts)]
            details.extend(records)
            raw = read(d / "pool.csv") if (d / "pool.csv").exists() else []
            for q in raw:
                if int(q["selected"]):
                    key = (int(q["site"]), int(q["state"]))
                    pos = [
                        s for s in seg if s["round"] == q["round"] and key in parse(s["injected"])
                    ]
                    assert len(pos) == 1
                    pool_rows.append(
                        dict(**prefix, **q, retained=int(key in parse(pos[0]["tail"])))
                    )
            assert sum(int(q["selected"]) for q in raw) == sum(bool(p["injected"]) for p in seg)
            family = {(int(q["site"]), int(q["state"])) for q in raw}
            labels = set()
            for q in records:
                if q["submitted"]:
                    k = (q["site"], q["state"])
                    labels.add(k)
                    picked[k].append(q)
            trials.append(
                dict(
                    **prefix,
                    proposals=len(raw),
                    clash=sum(not q["delta_kjmol"] for q in raw),
                    too_high=sum(bool(q["delta_kjmol"]) and not int(q["legal"]) for q in raw),
                    chosen=sum(int(q["selected"]) for q in raw),
                    invalid=sum(not int(q["valid"]) for q in seg),
                    nominated=len(records),
                    both=sum(q["both"] for q in records),
                    submitted=fmt(labels),
                    outside_pool=fmt(labels - family) if raw else "",
                    two_A=fmt({(q["site"], q["state"]) for q in records if q["from_two_A"]}),
                )
            )
    extra = []
    for key in sorted(picked, key=lambda k: (-len({q["seed"] for q in picked[k]}), k))[:6]:
        q = picked[key][0]
        extra.append(
            dict(
                site=key[0],
                state=key[1],
                seeds=len({r["seed"] for r in picked[key]}),
                trial=q["trial"],
                center=q["center"],
            )
        )
    out.mkdir(parents=True)
    for name, rows in [
        ("trials", trials),
        ("nominations", details),
        ("chosen", pool_rows),
        ("extension", extra),
    ]:
        if rows:
            save_csv(out / f"{name}.csv", rows)
        else:
            (out / f"{name}.csv").write_text("trial,site,state,center\n")
    lock = dict(
        search=digest, code=sha(__file__), files={p.name: sha(p) for p in sorted(out.glob("*.csv"))}
    )
    (out / "freeze.json").write_text(json.dumps(lock, indent=2) + "\n")
    print("predictions", sha(out / "freeze.json"))


def guard(root, out, receipt):
    if sha(out / "freeze.json") != receipt:
        raise ValueError("prediction receipt")
    lock = json.loads((out / "freeze.json").read_text())
    assert lock["code"] == sha(__file__)
    verify(root, lock["search"])
    for name, digest in lock["files"].items():
        if sha(out / name) != digest:
            raise ValueError("changed prediction")


if __name__ == "__main__":
    collect(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
