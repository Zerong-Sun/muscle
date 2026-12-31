"""Re-evaluate the original A4 alerts with independent simulator noise."""

import sys

import numpy as np
from records import ROOT, load, read, save, sha

sys.path.insert(0, str(ROOT.parents[2]))
from molecular_dynamics.database.frontier.a4.v1 import evaluate as ev

area = ROOT / "a4/v1"
run = area / "results/2026-12-29/run-01"
index = read(run / "groups.csv")
for r in index:
    r["tm_max"] = float(r["tm_max"])
pred = load(run / "predictions.json")
starts = dict(np.load(area / "inputs/starts.npz"))
archive = dict(np.load(area / "inputs/score.npz"))
first, _ = ev.evaluate(index, pred, starts, archive, False)
second, _ = ev.evaluate(index, pred, starts, archive, True)
old = ev.shortlist(first)
history = ev.confirm(old, first, second)
for r, s in zip(history, read(run / "review.csv"), strict=True):
    assert all(
        str(r[k]) == s[k]
        for k in ("far", "near", "temperature_K", "method", "triggered", "reproduced")
    )
    assert np.isclose(r["review_error_increase"], float(s["review_error_increase"]))
fresh = {}
cost = []
for p in sorted((ROOT / "a4/v2/results/2026-12-31/01-p0/reference").glob("*/*.json")):
    m = load(p)
    assert m["sha256"] == sha(p.with_suffix(".npz"))
    assert m["code"] == sha(ROOT / "d1/v2/transfer/reference.py")
    assert (m["seed"], m["steps"], m["force_field"], m["solvent"]) == (
        31903,
        5000,
        "ff14SB",
        "OBC2",
    )
    d, t = m["name"], m["temperature_K"]
    prep = ROOT / f"d1/v2/transfer/runs/2026-12-29-D1-E02/{d}/prep.npz"
    with np.load(prep) as a, np.load(p.with_suffix(".npz")) as b:
        assert np.array_equal(a["ca"], b["ca"]) and np.allclose(a["x0"][a["ca"]], starts[d])
        assert all(not np.array_equal(b["xyz"], archive[f"{d}_{t}_{j}"]) for j in (1, 2))
        fresh[f"{d}_{t}_2"] = b["xyz"]
    cost.append(
        dict(
            domain=d,
            K=t,
            seed=m["seed"],
            wall_s=m["wall_s"],
            cpu_s=m["cpu_s"],
            prep_sha=sha(prep),
            sha=m["sha256"],
        )
    )
assert len(fresh) == 8
third, _ = ev.evaluate(index, pred, starts, fresh, True)
for r in third:
    r["velocity"] = 31903
save("a4_reference", cost)
save("a4_scores", third)
new = ev.confirm(old, first, third)
pairs = []
for r, s in zip(history, new, strict=True):
    alarm = s["confidence_increase"] > 0 and s["review_error_increase"] > 0
    assert s["reproduced"] == (alarm and r["triggered"])
    pairs.append(
        dict(
            **r,
            third_delta=s["review_error_increase"],
            third_alarm=alarm,
            original_again=s["reproduced"],
            all_three=r["reproduced"] and s["reproduced"],
        )
    )
save("a4_pairs", pairs)
alerts = []
for k in sorted(ev.key(r) for r in third):
    part = [r for r in pairs if (r["far"], r["temperature_K"], r["method"]) == k]
    alerts.append(
        dict(
            domain=k[0],
            K=k[1],
            method=k[2],
            comparisons=len(part),
            **{
                field: sum(int(r[field]) for r in part)
                for field in (
                    "triggered",
                    "reproduced",
                    "third_alarm",
                    "original_again",
                    "all_three",
                )
            },
        )
    )
save("a4_alerts", alerts)
# Conditional follow-up registered after the third-seed results.
extra = []
for p in sorted((ROOT / "a4/v2/results/2026-12-31/01-p0/extra").glob("*/*.json")):
    m = load(p)
    assert m["sha256"] == sha(p.with_suffix(".npz")) and m["code"] == sha(
        ROOT / "d1/v2/transfer/reference.py"
    )
    assert (m["temperature_K"], m["seed"], m["steps"]) == (320, 31904, 5000)
    d = m["name"]
    z = np.load(p.with_suffix(".npz"))["xyz"]
    assert z.shape == fresh[d + "_320_2"].shape and not np.array_equal(z, fresh[d + "_320_2"])
    pred0 = next(r for r in pred if ev.key(r) == (d, 320, "physics"))
    err = ev.error(np.array(pred0["prob"]), ev.probabilities(ev.contacts(starts[d]), z))
    extra.append(
        dict(
            domain=d,
            K=320,
            seed=31904,
            method="physics",
            contact_mae=err,
            wall_s=m["wall_s"],
            cpu_s=m["cpu_s"],
            sha=m["sha256"],
        )
    )
assert [r["domain"] for r in extra] == ["1ng6A02", "2a28A00"]
save("a4_extra", extra)
