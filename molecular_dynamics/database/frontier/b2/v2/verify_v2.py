"""Offline provenance, geometry replay, path checks and a fresh export in a scratch directory."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pyarrow.parquet as pq
from analyze import analyze, rows
from crosscheck import crosscheck
from export_b2 import export
from select_checks import selections
from setup_b2 import DESIGN, HERE, INPUT, RESULT, V1, P, check, combinations, digest, read, table


def verify_files():
    for base in (V1, HERE):
        for line in (base / "SHA256SUMS").read_text().splitlines():
            checksum, name = line.split("  ", 1)
            if digest(base / name) != checksum:
                raise ValueError(f"SHA256 mismatch: {name}")


def audit_pool(root, n, s):
    folder = root / f"{n}_{s}"
    parent = INPUT / f"{n}_{s}_mixed"
    paired = root / f"{n}_{s}_paired"
    old = read(parent / "picks.json")
    check(parent / "frozen.json")
    check(paired / "frozen.json")
    res = read(folder / "scaled.json")
    attempts = {}
    for t in res["trials"]:
        i = t["id"]
        seq = attempts.setdefault(i, [])
        assert not seq or seq[-1]["reason"]
        assert t["fraction"] == P["amplitudes"][len(seq)]
        assert t["reconstruction_nm"] < 1e-7
        seq.append(t)
    assert set(attempts) == {
        r["id"]
        for r in old["info"]
        if r["method"] in P["shrink_only"] and r["rejection_reason"] == "clash"
    }
    assert res["updated"] == [i for i, x in attempts.items() if not x[-1]["reason"]]
    for i, x in attempts.items():
        if i in res["updated"]:
            a = x[-1]
            assert a["max_bond_nm"] <= 1e-7 and a["closure_nm"] < 2e-9
            assert (
                a["compression_nm"] <= DESIGN["max_heavy_compression_nm"] and a["swept_nm"] >= 0.19
            )
        else:
            assert len(x) == len(P["amplitudes"])
    with (
        np.load(folder / "updated.npz") as upd,
        np.load(parent / "pool.npz") as a,
        np.load(paired / "pool.npz") as b,
    ):
        y = a["xyz"]
        np.testing.assert_array_equal(res["updated"], upd["ids"])
        y[upd["ids"]] = upd["xyz"]
        np.testing.assert_array_equal(y, b["xyz"])
        np.testing.assert_array_equal(a["ca"], b["ca"])
        ca = a["ca"]
    assert read(folder / "fixed.json")["selected"] == old["selected"]
    all_picks = []
    for arm in P["arms"]:
        rules = read(folder / f"{arm}.json")
        allowed = {r["id"] for r in old["info"] if r["eligible"]} | set(rules["updated"])
        assert read(folder / "timing.json")[arm]["valid"] == len(allowed)
        for pol, (r, e) in DESIGN["policies"].items():
            picks = [p for p in rules["selected"] if p["policy"] == pol]
            assert [p["role"] for p in picks] == ["R"] * r + ["E"] * e
            assert len({p["id"] for p in picks}) == r + e
            assert all(p["id"] in allowed for p in picks)
            assert sum(p["steps"] for p in picks) == DESIGN["steps_total"]
        all_picks.extend(dict(r, arm=arm) for r in rules["selected"])
    assert all_picks == read(paired / "picks.json")["selected"]
    ids = sorted({r["id"] for r in all_picks})
    assert ids == read(paired / "physical.json")["ids"]
    logs = []
    for i in ids:
        log = read(paired / f"md_{i:02d}.json")
        assert log["steps"] == max(r["steps"] for r in all_picks if r["id"] == i)
        with np.load(paired / f"md_{i:02d}.npz") as a:
            assert all(np.isfinite(a[k]).all() for k in a.files)
            assert a["ca_xyz"].shape == (log["steps"] // 20, len(ca), 3)
            np.testing.assert_allclose(a["xyz"][:, ca], a["ca_xyz"], atol=1e-6)
        logs.append(log)
    return logs


def audit(root):
    if root.resolve() == RESULT.resolve():
        verify_files()
    for fname in ("frozen.json", "physical.json", "challenge/locked.json"):
        check(root / fname)
    logs = []
    for n, s in combinations():
        logs.extend(audit_pool(root, n, s))
    plan = read(root / "challenge/plan.json")
    assert plan["steps"] == P["restart_steps"] and plan["replicas"] == P["replicas"]
    assert plan["stride"] == P["stride"] and plan["dt_ps"] == P["dt_ps"]
    cases = plan["branches"]
    selected = selections(root)
    keys = [(r["domain"], r["seed"], r["id"]) for r in cases]
    assert keys == sorted({(r["domain"], r["seed"], r["id"]) for r in selected if r["kept_group"]})
    for k in range(len(cases)):
        for rep in (1, 2):
            f = root / "challenge" / f"case_{k:03d}_{rep}"
            log = read(f.with_suffix(".json"))
            assert (log["index"], log["rep"], log["steps"]) == (k, rep, P["restart_steps"])
            with np.load(f.with_suffix(".npz")) as z:
                assert len(z["ca_xyz"]) == len(z["u_kj_mol"]) == 25
                assert all(np.isfinite(z[key]).all() for key in z.files)
            logs.append(log)
    assert all(not r["error"] and r["max_constraint_nm"] <= 1e-5 for r in logs)
    assert len({r["velocity_seed"] for r in logs}) == len(logs)
    print(
        f"{len(logs)} trajectories, {len(cases)} cases, {len(selected)} slots verified.",
        flush=True,
    )
    with TemporaryDirectory() as scratch:
        dest = Path(scratch)
        table(dest / "selections.csv", selected)
        data = analyze(root, dest)
        assert len(data["accuracy"]) == 720 and len(data["comparison"]) == 48
        assert (
            len(data["rejections"]) + len([r for r in data["candidates"] if r["selected"]]) == 1280
        )
        export(root, dest)
        if root.resolve() == RESULT.resolve():
            crosscheck(dest)
        for p in dest.glob("*.csv"):
            assert p.read_bytes() == (root / p.name).read_bytes(), p.name
        for p in dest.glob("*.parquet"):
            assert pq.read_table(p).equals(pq.read_table(root / p.name)), p.name
        for row in rows(root / "handoff.csv"):
            assert all((root / row[k]).is_file() for k in ("placed", "restart_1", "restart_2"))
        print(f"Matched {len(list(dest.glob('*.csv')))} CSV and two Parquet files.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=RESULT)
    audit(parser.parse_args().root)
