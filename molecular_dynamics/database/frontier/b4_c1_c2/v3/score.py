"""Audit a V3 archive and derive the prespecified paired, whole-water-pair statistics."""

from time import perf_counter

# Start before heavy imports so the common scoring cost includes NumPy import.
START = perf_counter()

import argparse
from itertools import product
from pathlib import Path

import numpy as np
import study as s

METRICS = [f"cdf_{50 * (i + 1)}fs" for i in range(20)] + ["rmsd_nm", "retention", "mass"]


def check_box(root, rec, arm, pair, side, initial, idx, origin, seen):
    n = s.ARMS[arm]
    name = f"p{pair:02d}-{side}.npz"
    assert (rec["pair"], rec["side"], rec["archive_index"], rec["file"]) == (
        pair,
        side,
        3 * pair,
        name,
    )
    assert rec["steps"] == 500 * n and rec["roots"] == n and rec["sha"] == s.digest(root / name)
    with np.load(root / name, allow_pickle=False) as z:
        x = {k: z[k] for k in z.files}
    for arr in x.values():
        assert np.isfinite(arr).all()
    assert x["pre"].shape == x["post"].shape == (n, 10, len(idx))
    assert x["ca"].shape == (n, 35, 3)
    assert max(abs(x[name]).max() for name in ("pre", "post")) <= 180.0
    for key, stage in (("root", 0), ("refresh", 2)):
        for j, rs in enumerate(x[key]):
            expected = s.seed(arm, pair, side, stage, j)
            assert expected == int(rs) and expected not in seen
            seen.add(expected)
    distance, res, sign, done = s.progress(x["pre"], origin)
    parent, w = s.allocate(arm, pair, side, distance)
    np.testing.assert_array_equal(parent, x["parent"])
    np.testing.assert_allclose(w, x["group"], rtol=0, atol=1e-13)
    assert rec["surviving"] == len(set(parent))
    assert abs(w.sum() - 1) < 1e-13
    for j, p in enumerate(parent):
        axis = x["axis"][j]
        assert abs(np.linalg.norm(axis) - abs(sign[p])) < 1e-12
        active = arm == "joint" and not done[p] and sign[p] != 0
        _, bias, z, ratio = s.draw(
            int(x["refresh"][j]), len(initial), idx[res[p], -1], axis, active
        )
        np.testing.assert_allclose(
            [x[k][j] for k in ("shift", "project", "ratio")],
            [bias, z, ratio],
            rtol=1e-12,
            atol=1e-13,
        )
    np.testing.assert_allclose(
        s.estimate(x, origin, initial[s.ca_index()])[0], x["values"], rtol=1e-11, atol=1e-12
    )
    return x


def first_passage(x, origin, y, span, corrected=True):
    """Build a disjoint event ledger; pre-hit parents count once, not once per clone."""
    pre = s.confirmations(s.destination(x["pre"], origin), span)
    n = len(pre)
    hits = []
    risk = ~pre.any((1, 2))
    parent = x["parent"]
    w = x["group"] * (x["ratio"] if corrected else 1.0)
    events = np.concatenate([x["pre"][parent], x["post"]], axis=1)
    post = s.confirmations(s.destination(events, origin), span)
    for p in np.flatnonzero(~risk):
        hits.append((int(p), -1, pre[p], 1 / n))
    for j, p in enumerate(parent):
        if risk[p]:
            hits.append((int(p), j, post[j], float(w[j])))
    values = np.zeros(20)
    out = []
    for p, j, hit, weight in hits:
        times = np.flatnonzero(hit.any(1))
        frame = int(times[0]) + 1 if len(times) else 0
        if frame:
            values[frame - 1 :] += weight
        sites = np.flatnonzero(hit[frame - 1]).tolist() if frame else []
        out.append((p, j, frame, sites, weight))
    np.testing.assert_allclose(values, y[:20], rtol=0, atol=1e-12)
    return out


def simultaneous(values, reference, mix):
    delta = values - reference
    estimate = values.mean(0)
    errors = delta.mean(0)
    boot = mix @ delta
    lower, upper = np.quantile(boot, [0.025, 0.975], axis=0)
    scaled = abs(boot) / s.TOL
    joint = float(np.quantile(scaled.max(1), 0.95))
    return estimate, errors, lower, upper, joint, np.quantile(scaled, 0.95, axis=0)


def speed(direct, joint, audit):
    rows = list(product(range(3), repeat=3))

    def total(x):
        return np.asarray(x)[np.array(rows)].sum(1) + audit

    ratios = total(direct) / total(joint)
    return (
        (sum(direct) + audit) / (sum(joint) + audit),
        np.quantile(ratios, 0.025),
        np.quantile(ratios, 0.975),
    )


def audit(root, dest, started):
    dest.mkdir(parents=True, exist_ok=False)
    wall = s.read(root / "wall.json")
    freeze = s.read(root / "freeze.json")
    assert wall["freeze"] == s.digest(root / "freeze.json")
    assert freeze["inputs"] == s.sources() and freeze["arms"] == s.ARMS and freeze["seed"] == s.SEED
    for k in ("run.py", "study.py", "PROTOCOL.md"):
        assert freeze["source"][k] == s.digest(s.HERE / k)
    with np.load(s.SOURCE / "start.npz") as inp:
        initial = inp["explicit"]
    idx, labels = s.index()
    source = s.origin(initial, idx)
    ref = initial[s.ca_index()]
    sys_info = s.read(s.SOURCE / "models.json")["systems"]["explicit"]
    seen, ledgers = set(), set()
    costs, events, obs, site_counts, roots = [], [], [], [], []
    times = {k: np.zeros(3) for k in s.ARMS}
    methods = (*s.ARMS, "no_ratio")
    values = {(arm, span): np.full((15, 2, 23), np.nan) for arm in methods for span in (1, 3, 5)}
    for row in wall["ledger"]:
        arm, block = row["arm"], row["block"]
        assert (arm, block) not in ledgers
        ledgers.add((arm, block))
        folder = root / f"{arm}-{block}"
        assert row == s.read(folder / "timing.json") and row["sha"] == s.digest(
            folder / "ledger.json"
        )
        log = s.read(folder / "ledger.json")
        assert log["sites"] == labels and log["source"] == source.tolist()
        assert (
            log["system"] == sys_info["system_hash"] and log["properties"] == sys_info["properties"]
        )
        assert (log["arm"], log["block"]) == (arm, block)
        times[arm][block] = row["cold_s"]
        stages = ("prefix_s", "select_s", "refresh_suffix_s", "archive_s")
        durations = {k: sum(r[k] for r in log["rows"]) for k in stages}
        overhead = row["cold_s"] - log["setup_s"] - sum(durations.values())
        assert overhead >= 0
        costs.append(
            dict(
                arm=arm,
                block=block,
                cold_s=row["cold_s"],
                setup_s=log["setup_s"],
                **durations,
                other_s=overhead,
            )
        )
        for rec, (pair, side) in zip(
            log["rows"], product(range(block, 15, 3), range(2)), strict=True
        ):
            x = check_box(folder, rec, arm, pair, side, initial, idx, source, seen)
            parent = x["parent"]
            w = x["group"] * x["ratio"]
            roots.append(
                dict(
                    arm=arm,
                    pair=pair,
                    side=side,
                    n=len(parent),
                    distinct=len(set(parent)),
                    mass=w.sum(),
                    max_ratio=x["ratio"].max(),
                    min_ratio=x["ratio"].min(),
                    biased=int(x["shift"].sum()),
                    weight_ess=w.sum() ** 2 / (w @ w),
                )
            )
            for name in ("joint", "no_ratio") if arm == "joint" else (arm,):
                for span in (1, 3, 5):
                    y, hit, _ = s.estimate(x, source, ref, span, corrected=name != "no_ratio")
                    values[name, span][pair, side] = y
                    rows = first_passage(x, source, y, span, corrected=name != "no_ratio")
                    if span == 3:
                        obs.append(
                            dict(
                                arm=name, pair=pair, side=side, **dict(zip(METRICS, y, strict=True))
                            )
                        )
                        for p, j, frame, sites, weight in rows:
                            events.append(
                                dict(
                                    arm=name,
                                    pair=pair,
                                    side=side,
                                    parent=p,
                                    child=j,
                                    first_frame=frame,
                                    sites="|".join(labels[k] for k in sites),
                                    weight=weight,
                                )
                            )
    assert ledgers == set(product(s.ARMS, range(3)))
    assert all(np.isfinite(y).all() for y in values.values())
    assert len(seen) == 2 * 15 * 2 * sum(s.ARMS.values())
    assert len([r for r in events if r["arm"] == "ref"]) == 240
    nref = sum(r["first_frame"] > 0 for r in events if r["arm"] == "ref")
    support = 10 <= nref <= 230
    mix = np.random.default_rng([s.SEED, 99]).multinomial(15, [1 / 15] * 15, 20000) / 15
    records, summary, sensitivity = [], [], []
    for arm in methods:
        base = values["ref", 3].mean(1)
        data = values[arm, 3].mean(1)
        y, delta, lo, hi, bound, unit = simultaneous(data, base, mix)
        for i, m in enumerate(METRICS):
            records.append(
                dict(
                    arm=arm,
                    metric=m,
                    estimate=y[i],
                    difference=delta[i],
                    diff_lo=lo[i],
                    diff_hi=hi[i],
                    limit=s.TOL[i],
                    scaled95=unit[i],
                )
            )
        fail = [k for k, d in zip(METRICS, unit, strict=True) if d > 1]
        passed = bool(arm in ("direct", "joint") and support and bound <= 1)
        summary.append(
            dict(
                arm=arm,
                hit_05=y[9],
                hit_10=y[19],
                rmsd_nm=y[20],
                retention=y[21],
                mass=y[22],
                bound=bound,
                pass_quality=passed,
                fail_individual="|".join(fail),
            )
        )
        by = [r for r in events if r["arm"] == arm and r["first_frame"]]
        for k, lab in enumerate(labels):
            selected = [r for r in by if lab in r["sites"].split("|")]
            site_counts.append(
                dict(
                    arm=arm,
                    site=lab,
                    initial_deg=s.chi(initial[idx])[k],
                    baseline=int(source[k]),
                    first_records=len(selected),
                    first_mass=sum(r["weight"] for r in selected) / 30,
                )
            )
        for span in (1, 3, 5):
            h = values[arm, span][:, :, 19].mean(1)
            q = np.quantile(mix @ h, [0.025, 0.975])
            sensitivity.append(dict(arm=arm, span=span, estimate=h.mean(), lo=q[0], hi=q[1]))
    for key, rows in (
        ("costs", costs),
        ("events", events),
        ("boxes", obs),
        ("sites", site_counts),
        ("ancestry", roots),
        ("accuracy", records),
        ("summary", summary),
        ("duration", sensitivity),
    ):
        s.table(dest / f"{key}.csv", rows)
    elapsed = perf_counter() - started
    quality = all(r["pass_quality"] for r in summary if r["arm"] in ("direct", "joint"))
    ratio, lo, hi = speed(times["direct"], times["joint"], elapsed)
    result = dict(
        arm_seconds={k: v.sum() + elapsed for k, v in times.items()},
        audit_s=elapsed,
        ref_hits=nref,
        ref_censored=240 - nref,
        support=bool(support),
        comparable=quality,
        ratio=ratio if quality else None,
        low=lo if quality else None,
        high=hi if quality else None,
        hundred=bool(quality and lo >= 100),
        wall_s=wall["elapsed_s"],
        files={p.name: s.digest(p) for p in sorted(dest.glob("*.csv"))},
        inputs=dict(wall=s.digest(root / "wall.json"), program=s.digest(Path(__file__))),
    )
    s.dump(dest / "decision.json", result)
    print(result)
    for line in summary:
        print(line)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=s.OUT)
    parser.add_argument("--out", type=Path, default=s.OUT / "analysis")
    opt = parser.parse_args()
    audit(opt.root, opt.out, START)
