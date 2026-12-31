"""Same endpoint gates as V31 plus strict source and independent paired retention."""

import json
import sys
from pathlib import Path
from time import perf_counter as now

import numpy as np

import trial40 as t
import score37 as a  # noqa: E402

ROOT = t.HERE.parent


def evaluate(d, folder):
    tic = now()
    ledger = a.read(folder / "ledger.json")
    g = a.ref.Geometry(d)
    pairs = t.tr.f.geometry(d)[2]
    other = a.ref.contact_pairs(len(g.ca), pairs)
    axes = [a.ref.axis(x, pairs, other)[1] for x in a.ref.load_held(d)]
    assert all(z is not None for z in axes)
    with np.load(folder / "trial.npz") as z:
        x, y, paths, ends = [z[k] for k in ("x", "y", "paths", "ends")]
    src, scores = a.labels_and_axes(d, x)
    proposal, p_axes = a.labels_and_axes(d, y)
    rows = []
    for i, r in enumerate(ledger["records"]):
        s = int(src[i])
        take = r["take"]
        assert r["s"] == s and r["end"] == proposal[i]
        first = bool(s and min(scores[i]) >= 0.5)
        geometry = g.gate(x[i])
        for arm in (0, 1):
            path = paths[i, arm]
            init = y[i] if take and arm else x[i]
            np.testing.assert_allclose(path[0], init[g.ca], rtol=0, atol=1.0e-6)
            np.testing.assert_array_equal(path[-1], ends[i, arm, g.ca])
            final = path[-3:]
            states = a.ref.states(final, pairs)
            opposite = bool(s and (states == -s).all())
            check = bool(
                geometry and g.gate(init) and g.gate(ends[i, arm]) and g.backbone(path[None])[0]
            )
            target = [a.ref.project(final, other, axis, -s) for axis in axes] if s else [-1.0] * 3
            local = opposite and check
            strict = local and first and min(target) >= 0.5
            rows.append(
                dict(
                    domain=d,
                    k=r["k"],
                    j=r["j"],
                    arm=arm,
                    s=s,
                    take=arm * take,
                    source_axes=int(first),
                    proposal_both=int(bool(arm * take and first and min(p_axes[i]) >= 0.5)),
                    geometry=int(check),
                    opposite=int(opposite),
                    local=int(local),
                    local_after_swap=int(local and arm * take),
                    strict=int(strict),
                    strict_after_swap=int(strict and arm * take),
                    **{f"axis{j + 2}": float(v) for j, v in enumerate(target)},
                )
            )
    timing = dict(
        total_s=ledger["total_s"],
        fit_s=ledger["fit_s"],
        proposal_s=sum(r["proposal_s"] for r in ledger["records"]),
        direct_md_s=sum(r["md_s"][0] for r in ledger["records"]),
        swap_md_s=sum(r["md_s"][1] for r in ledger["records"]),
        warm_s=sum(r["warm_s"] for r in ledger["records"]),
        score_s=now() - tic,
    )
    return rows, timing


def summarize(rows):
    measures = [
        "take",
        "source_axes",
        "proposal_both",
        "geometry",
        "opposite",
        "local",
        "local_after_swap",
        "strict",
        "strict_after_swap",
    ]
    result = []
    for domain in (*a.DOMAINS, "all"):
        for k in (0, 1, 2):
            for arm in (0, 1):
                group = [
                    r
                    for r in rows
                    if domain in ("all", r["domain"]) and k in (2, r["k"]) and r["arm"] == arm
                ]
                assert all(r["s"] == 1 - 2 * r["k"] for r in group)
                rec = dict(domain=domain, k=k, arm=arm, n=len(group))
                for key in measures:
                    rec[key] = sum(r[key] for r in group)
                    paired = np.array([r[key] for r in group]).reshape(-1, 2).all(1)
                    rec["pair_" + key] = int(paired.sum())
                result.append(rec)
    return result


def costs(clocks):
    c = a.read(ROOT / "v31/results/comparison.json")["combined"]["deep"]["complete_s"]
    extra = a.read(ROOT / "v35/checks/results/assessment.json")["total_s"]
    sums = {k: sum(q[k] for q in clocks.values()) for k in next(iter(clocks.values()))}
    # All unused computation is removed only where a separate clock exists.
    both = sums["total_s"] + sums["score_s"]
    direct = both - sums["swap_md_s"] - sums["fit_s"] - sums["proposal_s"]
    swap = both - sums["direct_md_s"]
    return dict(
        domains=clocks,
        combined=sums,
        v31_s=c,
        v35_s=extra,
        shared_model_s=c + extra,
        joint_s=both,
        direct_s=direct,
        swap_s=swap,
        charged_direct_s=direct + c + extra,
        charged_swap_s=swap + c + extra,
        actual_combined_s=both + c + extra,
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    rows = []
    clocks = {}
    for d in a.DOMAINS:
        detail, clocks[d] = evaluate(d, root / d)
        rows.extend(detail)
    a.save(root / "review.csv", rows)
    a.save(root / "summary.csv", summarize(rows))
    (root / "costs.json").write_text(json.dumps(costs(clocks), indent=2) + "\n")
