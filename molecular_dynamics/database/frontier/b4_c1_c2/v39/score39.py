"""Audit energy, log volume, support, reference axes and cost on exactly the same starts."""

import json
import sys
from pathlib import Path
from time import perf_counter as now

import chart39 as c
import numpy as np
import score37 as a


def domain(name, root):
    start = now()
    folder = root / name
    src = c.HERE.parent / "v38/results" / name
    rows = a.rows(src / "shots.csv")
    raw = a.read(folder / "proposals.json")
    ener = a.read(folder / "energy.json")
    assert ener["system"] == a.read(src / "ledger.json")["system"]
    with np.load(folder / "proposal.npz") as z:
        y = z["y"]
    with np.load(src / "shots.npz") as z:
        x = z["x"][[r["i"] for r in raw["records"]]]
        both = np.concatenate([x, y])
        volume = a.log_metric(both, z["p"], z["h"], z["mass"])
    state, axes = a.labels_and_axes(name, both)
    details = []
    n = len(y)
    for j, (r, e1) in enumerate(zip(raw["records"], ener["e1"], strict=True)):
        i = r["i"]
        orig = rows[i]
        assert state[j] == r["s"] == int(orig["s"])
        assert r["fs"] == int(orig["fs"])
        if not r["ok"]:
            np.testing.assert_array_equal(x[j], y[j])
        supported = bool(r["ok"] and state[j] * state[j + n] == -1)
        axes_pass = bool(supported and (axes[j] >= 0.5).all() and (axes[j + n] >= 0.5).all())
        e0 = float(orig["e0"])
        corr = volume[j + n] - volume[j]
        ratio = (e0 - e1) / a.RT + corr + r["jac"]
        u = np.log(float(orig["u"]))
        details.append(
            dict(
                domain=name,
                i=i,
                fs=r["fs"],
                s=r["s"],
                end=int(state[j + n]),
                ok=int(r["ok"]),
                supported=int(supported),
                axes_pass=int(axes_pass),
                v38_du=float(orig["e1"]) - e0,
                v38_take=int(orig["accept"]),
                du=e1 - e0,
                metric=corr,
                jac=r["jac"],
                rev_jac=r["rev_jac"],
                back=r["back"],
                ratio=ratio,
                logu=u,
                accepted=int(supported and u < ratio),
                accepted_axes=int(axes_pass and u < ratio),
                changed=int(supported and ((u < ratio) != (u < ratio - r["jac"]))),
            )
        )
    cost = dict(mapping_s=raw["total_s"], energy_s=ener["energy_s"], scoring_s=now() - start)
    return details, cost


def stats(details):
    out = []
    for name in (*a.DOMAINS, "all"):
        for t in (16, 64):
            rows = [r for r in details if r["fs"] == t and name in ("all", r["domain"])]
            ok = [r for r in rows if r["ok"]]
            sup = [r for r in ok if r["supported"]]
            dual = sum(
                all(
                    any(r["accepted"] and r["s"] == s and r["domain"] == d for r in rows)
                    for s in (-1, 1)
                )
                for d in a.DOMAINS
            )
            out.append(
                dict(
                    domain=name,
                    fs=t,
                    n=len(rows),
                    valid=len(ok),
                    supported=len(sup),
                    accepted=sum(r["accepted"] for r in rows),
                    accepted_axes=sum(r["accepted_axes"] for r in rows),
                    domains_both=dual,
                    changed=sum(r["changed"] for r in sup),
                    med_du=np.median([r["du"] for r in sup]),
                    med_v38_same=np.median([r["v38_du"] for r in sup]),
                    lower_du=sum(r["du"] < r["v38_du"] for r in sup),
                    best_log_a=max(min(0.0, r["ratio"]) for r in sup),
                    max_log_jac=max(abs(r["jac"]) for r in ok),
                    max_log_resid=max(abs(r["jac"] + r["rev_jac"]) for r in ok),
                    max_back_nm=max(r["back"] for r in ok),
                )
            )
    return out


if __name__ == "__main__":
    root = Path(sys.argv[1])
    records = []
    cost = {}
    for d in a.DOMAINS:
        rows, cost[d] = domain(d, root)
        records.extend(rows)
    a.save(root / "analysis.csv", records)
    a.save(root / "summary.csv", stats(records))
    (root / "costs.json").write_text(json.dumps(cost, indent=2) + "\n")
