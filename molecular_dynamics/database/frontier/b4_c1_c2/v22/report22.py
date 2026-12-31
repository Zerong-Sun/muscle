"""Matched descriptive comparisons; no trajectory labels or post-screen selection."""

import argparse
import csv
from itertools import product
from pathlib import Path
from time import perf_counter

START = perf_counter()
import generate22 as gen  # noqa: E402
import numpy as np  # noqa: E402

ARMS = ("joint", "locked", "control", "heavy_only")
COMPARISONS = (("joint", "locked"), ("locked", "heavy_only"), ("joint", "control"))


def csv_table(path, rows):
    with path.open("x", newline="") as stream:
        out = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def paired(diffs):
    data = np.asarray(diffs).reshape(4, 4)
    draws = np.array(list(product(range(4), repeat=4)))
    values = np.median(data[draws], axis=(1, 2))
    return dict(
        wins=int((data < 0).sum()),
        losses=int((data > 0).sum()),
        paired_median=float(np.median(data)),
        resampled_lo=float(np.quantile(values, 0.025)),
        resampled_hi=float(np.quantile(values, 0.975)),
    )


def make_report(root, dest):
    dest.mkdir(exist_ok=False)
    nodes, records, summary = [], [], []
    physical = gen.read(root / "physical.json")
    receipt = gen.read(root / "ablation/receipt.json")
    pool = gen.read(root / "pool.json")
    assert pool["sha256"] == gen.digest(root / "pool.npz") == receipt["measured_pool"]
    assert physical["archive"] == gen.digest(root / "physical.npz")
    assert receipt["physical"] == gen.digest(root / "ablation/physical.npz")
    with np.load(root / "physical.npz") as f:
        labels = f["labels"]
        names = f["names"]
        assert list(f["arms"]) == list(ARMS[:3])
        obs = {k: f[k] for k in ("potential", "components", "rms_force", "max_force", "atom")}
    with np.load(root / "ablation/physical.npz") as z:
        np.testing.assert_array_equal(z["names"], names)
        obs = {k: np.concatenate([arr, z[k][None]], axis=0) for k, arr in obs.items()}
    np.testing.assert_allclose(obs["components"].sum(-1), obs["potential"], atol=2e-5, rtol=1e-9)
    np.testing.assert_allclose(obs["potential"][:, :, 0], obs["potential"][0, 0, 0], atol=1e-7)
    for z, (arm, prefix) in enumerate(
        zip(ARMS, ("", "locked_", "control_", "ablation/locked_"), strict=True)
    ):
        geo = gen.read(root / (prefix + "geometry.json"))
        file = root / (prefix + "paths.npz")
        assert geo["sha256"] == gen.digest(file)
        if z < 3:
            assert physical["paths"][file.name] == geo["sha256"]
        with np.load(file) as archive:
            angles, kinds = archive["angles"], archive["kinds"]
        items = []
        for i, cand in enumerate(geo["candidates"]):
            assert cand["id"] == i
            delta = obs["potential"][z, i] - obs["potential"][z, i, 0]
            peak = obs["max_force"][z, i]
            checks = cand["nodes"]
            for j, check in enumerate(checks):
                pieces = obs["components"][z, i, j] - obs["components"][z, i, 0]
                nodes.append(
                    dict(
                        arm=arm,
                        id=i,
                        node=j,
                        valid=int(check["ok"]),
                        min_target_nm=check["min_nm"],
                        heavy_clashes=check["clashes"],
                        h_heavy=check["h_heavy"],
                        hh=check["h_h"],
                        near_nm=check["nearest_nm"],
                        near_a=check["nearest"][0],
                        near_b=check["nearest"][1],
                        energy_kj_mol=obs["potential"][z, i, j],
                        delta_kj_mol=delta[j],
                        force_max=peak[j],
                        force_rms=obs["rms_force"][z, i, j],
                        force_max_atom=labels[obs["atom"][z, i, j]],
                        **dict(zip(names, pieces, strict=True)),
                    )
                )
            targets = np.array([q["min_nm"] for q in checks])
            row = dict(
                arm=arm,
                id=i,
                source=cand["block"],
                strength=cand["slot"],
                scale=cand["scale"],
                pass_old=int(all(q["old_ok"] for q in checks)),
                valid=int(cand["valid"]),
                open=int(targets[-1] >= 0.83),
                monotone=int(np.all(np.diff(targets) >= 0)),
                min_target_nm=targets[-1],
                converged=int(cand["converged"]),
                iters=cand["iterations"],
                h_heavy=sum(q["h_heavy"] for q in checks),
                hh=sum(q["h_h"] for q in checks),
                heavy_clashes=sum(q["clashes"] for q in checks),
                max_bond_error=max(q["bond_error_nm"] for q in checks),
                delta_end=delta[-1],
                delta_peak=delta.max(),
                force_end=peak[-1],
                force_peak=peak.max(),
                rms_force_end=obs["rms_force"][z, i, -1],
                chi_rms_deg=np.degrees(np.sqrt(np.mean(angles[i, kinds == "chi"] ** 2))),
                terminal_rms_deg=np.degrees(np.sqrt(np.mean(angles[i, kinds == "terminal"] ** 2))),
            )
            items.append(row)
        records.extend(items)
        totals = {
            k: sum(o[k] for o in items)
            for k in [
                "pass_old",
                "valid",
                "open",
                "monotone",
                "converged",
                "h_heavy",
                "hh",
                "heavy_clashes",
            ]
        }
        medians = {
            f"median_{k}": np.median([o[k] for o in items])
            for k in ["delta_end", "delta_peak", "force_end", "force_peak", "rms_force_end"]
        }
        summary.append(
            dict(
                arm=arm,
                **totals,
                **medians,
                max_delta=max(o["delta_peak"] for o in items),
                max_force=max(o["force_peak"] for o in items),
                max_bond_error=max(o["max_bond_error"] for o in items),
                generation_s=geo["generation_s"],
                screen_s=geo["screen_s"],
            )
        )
    indexed = {(r["arm"], r["id"]): r for r in records}
    pairs, stats = [], []
    for a, b in COMPARISONS:
        for metric in ["delta_end", "delta_peak", "force_end", "force_peak", "rms_force_end"]:
            diff = []
            for i in range(16):
                x, y = indexed[a, i][metric], indexed[b, i][metric]
                diff.append(x - y)
                pairs.append(
                    dict(
                        first=a,
                        second=b,
                        id=i,
                        metric=metric,
                        first_value=x,
                        second_value=y,
                        difference=x - y,
                    )
                )
            stats.append(dict(first=a, second=b, metric=metric, **paired(diff)))
    for name, data in [
        ("nodes", nodes),
        ("cases", records),
        ("summary", summary),
        ("pairs", pairs),
        ("paired", stats),
    ]:
        csv_table(dest / f"{name}.csv", data)
    costs = dict(
        pool_s=pool["total_s"],
        prespecified_controls_s=gen.read(root / "control_cost.json")["elapsed_s"],
        prespecified_physics_s=physical["total_s"],
        posthoc_s=receipt["elapsed_s"],
        report_s=perf_counter() - START,
    )
    costs["sum_s"] = sum(costs.values())
    gen.save(
        dest / "accounting.json",
        dict(
            times=costs,
            program=gen.digest(Path(__file__)),
            speed=None,
            files={f.name: gen.digest(f) for f in sorted(dest.glob("*.csv"))},
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("root", type=Path)
    cli.add_argument("dest", type=Path)
    args = cli.parse_args()
    make_report(args.root, args.dest)
