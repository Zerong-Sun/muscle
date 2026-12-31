"""Matched comparison of the original versus guarded minimizer. With archived features, no GPU."""

import argparse
import csv
import sys
from pathlib import Path
from time import perf_counter

import guard
import numpy as np

sys.path.insert(0, str(guard.V9))
import review as r  # noqa: E402

c = r.c


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def compare(out, folder):
    start = perf_counter()
    ref = guard.OUT9
    a, b = ref / "analysis", out / "analysis"
    contract = c.read(out / "guard.json")
    assert c.digest(out / "guard.json") == c.read(out / "wall.json")["guard_hash"]
    assert contract["expression"] == guard.EXPR and len(contract["ledger"]) == 80
    assert contract["sites"] == [list(z) for z in guard.centers(c.lines)]
    assert all(
        t["active"] == guard.K and t["released"] == 0 and t["sites"] == 44
        for t in contract["ledger"]
    )
    _, raw, dirs, xyz, logs = r.load(out)
    _, old_raw, old_dirs, old_xyz, controls = r.load(ref)
    np.testing.assert_array_equal(raw, old_raw)
    np.testing.assert_array_equal(dirs, old_dirs)
    pairs = []
    flips, base = r.e.chirality(xyz), r.e.chirality(old_xyz)
    for i, (one, two) in enumerate(zip(rows(a / "paths.csv"), rows(b / "paths.csv"), strict=True)):
        assert i == int(one["path"]) == int(two["path"])
        row = dict(
            path=i,
            direction=dirs[i],
            v9_flip_nodes=int((base[i] > 0).any((1, 2)).sum()),
            v12_flip_nodes=int((flips[i] > 0).any((1, 2)).sum()),
        )
        for metric in ("new_endpoints", "new_monotone", "new_chirality", "accepted", "direct_hits"):
            row["v9_" + metric.removeprefix("new_")] = one[metric]
            row["v12_" + metric.removeprefix("new_")] = two[metric]
        for label, values in (("v9", base), ("v12", flips)):
            for phase, step in (("min", 0), ("settled", 1), ("end", 5)):
                row[f"{label}_{phase}_bad_nodes"] = int((values[i, :, :, step] > 0).any(1).sum())
        pairs.append(row)
    r.e.table(folder / "paired.csv", pairs)
    timing = []
    for old, new, guarded in zip(controls, logs, contract["ledger"], strict=True):
        line = {
            k: new[k]
            for k in ("path", "node", "repeat", "velocity_seed", "thermostat_seed", "weight")
        }
        assert all(old[k] == v for k, v in line.items())
        for k in ("setup_s", "min_s", "md_s", "compute_s"):
            line["delta_" + k] = new[k] - old[k]
        timing.append(dict(**line, guard_build_s=guarded["setup"], disable_s=guarded["disable"]))
    r.e.table(folder / "timing.csv", timing)
    totals = [c.read(x / "decision.json")["times"] for x in (a, b)]
    extra = perf_counter() - start
    delta = {key: totals[1][key] - totals[0][key] for key in ("build", "gpu", "audit_s", "all_s")}
    for key in ("setup_s", "min_s", "md_s", "compute_s"):
        delta[key] = sum(row["delta_" + key] for row in timing)
    result = dict(
        delta_s=delta,
        report_s=extra,
        total_with_comparison_s=totals[1]["all_s"] + extra,
        program=c.digest(Path(__file__)),
    )
    c.dump(folder / "difference.json", result)
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("out", type=Path)
    x = cli.parse_args()
    dest = x.out / "paired"
    dest.mkdir(exist_ok=False)
    print(compare(x.out, dest))
