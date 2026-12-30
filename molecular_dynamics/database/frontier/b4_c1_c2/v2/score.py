"""Analyze paired, fresh launches against archived C5 launches on the same waters."""

from time import perf_counter

# ruff: noqa: E402
# Charge imports to the common CPU analysis.
t_import = perf_counter()
import argparse
import sys

import numpy as np
from design import (
    HERE,
    ORDER,
    RADIUS,
    RAW,
    ROOT,
    digest,
    dump,
    read,
    rows,
    select,
    table,
    validate,
    velocity_seed,
)

sys.path.insert(0, str(HERE.parents[4]))
from molecular_dynamics.database.frontier.c5.v1.physical.common import aligned_rmsd, ca_index

OUT = HERE / "results/Villin-002"
RESULT = HERE / "analysis"
NAMES = ["hit_cdf", "peak_nm", "rg_nm", "native", "near", "rmsf_nm"]
LIMIT = [0.10, 0.0015, 0.0015, 0.01, 0.01, 0.002]
MARGIN = [0.03, 0.0005, 0.0005, 0.003, 0.003, 0.0008]
FIELDS = [slice(0, 10), slice(10, 11), slice(11, 12), slice(12, 13), slice(13, 14), slice(14, 49)]


def indicators(x, ref):
    """Per-trajectory statistics, computed for observed complete paths only."""
    if x.ndim != 4 or x.shape[1:] != (10, 35, 3) or not np.isfinite(x).all():
        raise ValueError("invalid trajectory")
    ac = x.astype(float) - x.astype(float).mean(2, keepdims=True)
    r = ref - ref.mean(0)
    u, _, vt = np.linalg.svd(ac.swapaxes(-1, -2) @ r)
    u[..., :, -1] *= np.linalg.det(u @ vt)[..., None]
    y = ac @ (u @ vt)
    rmsd = np.sqrt(np.sum((y - r) ** 2, axis=-1).mean(-1))
    np.testing.assert_allclose(rmsd, aligned_rmsd(x, ref), rtol=1e-10, atol=1e-12)
    cdf = np.maximum.accumulate(rmsd >= RADIUS, axis=1)
    rg = np.sqrt((ac[:, -1] ** 2).sum(-1).mean(-1))
    rmsf = np.sqrt(((y - y.mean(1, keepdims=True)) ** 2).sum(-1).mean(1))
    i, j = np.triu_indices(35, k=4)
    dist = np.linalg.norm(ref[i] - ref[j], axis=1)

    def contact(mask):
        assert mask.sum()
        d = ac[:, :, i[mask]] - ac[:, :, j[mask]]
        return ((d * d).sum(-1) < 0.8**2).mean((1, 2))

    return np.column_stack(
        (cdf, rmsd.max(1), rg, contact(dist < 0.8), contact((dist >= 0.8) & (dist < 1.2)), rmsf)
    )


def block_mean(v, w):
    assert v.shape[:3] == w.shape
    assert (w >= 0).all()
    np.testing.assert_allclose(w.sum(2), 1)
    return np.sum(v * w[..., None], axis=2).mean(1)


def reference(ref):
    with np.load(RAW / "frames.npz") as archive:
        all_x = archive["ca"]
    assert all_x.shape == (1200, 10, 35, 3)
    data = rows(RAW / "runs.csv")
    index = np.full((48, 2, 12), -1, dtype=int)
    for r in data:
        if r["arm"] == "repeat":
            continue
        key = (int(r["block"]) - 24, ("water0", "water1").index(r["arm"]), int(r["draw"]))
        assert index[key] == -1
        index[key] = int(r["id"])
    assert (index >= 0).all() and len(np.unique(index)) == 1152
    values = indicators(all_x[index.ravel()], ref).reshape((48, 2, 12, -1))
    return values.mean((1, 2)), int(values[:, :, :, 9].sum())


def load_arm(arm, ref, wall):
    x = np.full((48, 2, 4, 10, 35, 3), np.nan, np.float32)
    w = np.zeros((48, 2, 4), int)
    vhash = np.full((48, 2, 4), "", dtype="U64")
    energy = []
    steps = 0
    account = []
    for half in (0, 1):
        dest = OUT / f"{arm}-{half}"
        job = next(r for r in wall if r["method"] == arm and int(r["half"]) == half)
        assert digest(dest / "receipt.json") == job["receipt"]
        receipt = read(dest / "receipt.json")
        assert receipt["method"] == arm and receipt["half"] == half
        assert receipt["system"] == read(RAW / "models.json")["systems"]["explicit"]["system_hash"]
        assert receipt["hardware"] == read(RAW / "models.json")["systems"]["explicit"]["properties"]
        assert set(receipt["files"]) == {"frames.npz", "costs.csv", "runs.csv"}
        for name, h in receipt["files"].items():
            assert digest(dest / name) == h
        with np.load(dest / "frames.npz") as data:
            x[24 * half : 24 * half + 24] = data["ca"]
        for r in rows(dest / "runs.csv"):
            key = (int(r["block"]) - 24, int(r["water"]), int(r["draw"]))
            assert key[0] // 24 == half and not vhash[key]
            assert int(r["seed"]) == velocity_seed(key[0] + 24, key[2])
            vhash[key] = r["v_hash"]
            w[key] = int(r["weight"])
            steps += int(r["steps"])
            assert int(r["steps"]) == (100 if w[key] else 40)
            if w[key]:
                energy.append(abs(float(r["e1"]) - float(r["e0"])) / 8867)
            else:
                assert not r["e1"]
        timing = rows(dest / "costs.csv")
        assert len(timing) == 48
        account.append(
            dict(
                method=arm,
                half=half,
                wall_s=float(job["wall_s"]),
                setup_s=receipt["setup_s"],
                simulation_s=receipt["simulation_s"],
                save_s=receipt["save_s"],
                **{
                    name: sum(float(r[name]) for r in timing)
                    for name in ("prefix_s", "select_s", "checkpoint_s", "suffix_s")
                },
            )
        )
    assert np.all(vhash != "") and (w.sum(2) == 4).all()
    # Shared seeds produce the same draws before velocity constraints. The
    # projection depends on water coordinates, so compare hashes within bath
    # across methods in paired(), never across distinct water environments.
    observed = w > 0
    assert np.isnan(x[~observed][:, 4:]).all() and np.isfinite(x[:, :, :, :4]).all()
    progress = aligned_rmsd(x[:, :, :, :4], ref)
    if arm == "screen":
        for i, j in np.ndindex(48, 2):
            np.testing.assert_array_equal(w[i, j], select(progress[i, j], i + 24, j))
    else:
        assert (w == 1).all()
    values = np.zeros((48, 2, 4, 49))
    values[observed] = indicators(x[observed], ref)
    counts = observed.sum(2, keepdims=True)
    stats = block_mean(values, w / 4)
    unweighted = block_mean(values, observed / counts)
    assert np.isfinite(energy).all()
    return dict(
        x=x,
        w=w,
        stats=stats,
        naive=unweighted,
        vals=values,
        vhash=vhash,
        energy=max(energy),
        steps=steps,
        account=account,
        progress=progress,
    )


def paired(a, b):
    selected = b["w"] > 0
    prefix = float(np.abs(a["x"][:, :, :, :4] - b["x"][:, :, :, :4]).max())
    suffix = float(np.abs(a["x"][selected][:, 4:] - b["x"][selected][:, 4:]).max())
    diff = (a["vals"][selected][:, :10] != b["vals"][selected][:, :10]).any(axis=1)
    max_e = max(a["energy"], b["energy"])
    mismatch = int((a["vhash"] != b["vhash"]).sum())
    return dict(
        prefix_delta_nm=prefix,
        suffix_delta_nm=suffix,
        time_mismatch=int(diff.sum()),
        velocity_mismatch=mismatch,
        max_energy_per_atom=max_e,
        passed=bool(
            max(prefix, suffix) <= 1e-4 and not diff.any() and mismatch == 0 and max_e <= 0.01
        ),
    )


def error(x):
    return np.stack([np.abs(x[..., s]).max(-1) for s in FIELDS], axis=-1)


def gates(a, b, ref, naive):
    assert a.shape == b.shape == ref.shape == (48, 49)
    groups = np.random.default_rng(ROOT + 1).multinomial(48, np.full(48, 1 / 48), size=20000) / 48
    direct = error(groups @ (a - ref))
    screen = error(groups @ (b - ref))
    hi = np.quantile(np.stack([direct, screen, screen - direct]), 1 - 0.05 / 18, axis=1)
    points = [error((r - ref).mean(0)) for r in (a, b, naive)]
    results = []
    for i, name in enumerate(NAMES):
        results.append(
            dict(
                metric=name,
                limit=LIMIT[i],
                margin=MARGIN[i],
                direct=points[0][i],
                screen=points[1][i],
                uncorrected=points[2][i],
                direct_upper=hi[0, i],
                screen_upper=hi[1, i],
                extra_upper=hi[2, i],
                absolute_pass=bool(max(hi[:2, i]) <= LIMIT[i]),
                noninferior=bool(hi[2, i] <= MARGIN[i]),
                strict=bool(hi[2, i] <= 0),
            )
        )
    return results


def counterfactual(direct):
    """Post hoc selection-noise diagnostic conditional on the 384 realized full paths."""
    rows = []
    hit = direct["vals"][..., 9]
    estimates = []
    mean = []
    var = []
    for b, w in np.ndindex(48, 2):
        p = direct["progress"][b, w]
        chosen = select(p, b + 24, w) == 1
        z = hit[b, w]
        h = float(z[chosen][0])
        other = z[~chosen]
        ht = (h + 3 * other) / 4
        np.testing.assert_allclose(ht.mean(), z.mean())
        mean.append([h, other.mean()])
        var.append(ht.var())
        estimates.append(ht)
        rows.append(
            dict(
                block=b + 24,
                water=w,
                top_hit=int(h),
                remaining_hits=int(other.sum()),
                direct=z.mean(),
                conditional_mean=ht.mean(),
                conditional_variance=ht.var(),
                naive_mean=(h + other.mean()) / 2,
            )
        )
    return rows, dict(
        top_fraction=float(np.mean(mean, axis=0)[0]),
        other_fraction=float(np.mean(mean, axis=0)[1]),
        additional_sd=float(np.sqrt(np.sum(var)) / 96),
        uncorrected_mean=float(np.mean(mean)),
        corrected_mean=float(np.mean(estimates)),
    )


def verify_raw():
    validate(True)
    assert digest(RAW / "costs.csv") == read(RAW / "sealed.json")["sha256"]["costs.csv"]
    packet = read(OUT / "completed.json")
    for key, name in (("wall", "wall.csv"), ("freeze", "freeze.json")):
        assert packet[key] == digest(OUT / name)
    frozen = read(OUT / "freeze.json")
    assert frozen["seed"] == ROOT
    for k, v in frozen["source"].items():
        assert digest(HERE.parents[1] / k) == v
    wall = rows(OUT / "wall.csv")
    assert [(r["method"], int(r["half"])) for r in wall] == list(ORDER)
    return wall


def analyze(dest=None):
    wall = verify_raw()
    with np.load(RAW / "start.npz") as inputs:
        ref = inputs["explicit"][ca_index()]
    historical, reference_hits = reference(ref)
    o = perf_counter()
    direct = load_arm("direct", ref, wall)
    t1 = perf_counter()
    screen = load_arm("screen", ref, wall)
    t2 = perf_counter()
    assert direct["steps"] == 38400 and screen["steps"] == 26880
    paired_report = paired(direct, screen)
    g = gates(direct["stats"], screen["stats"], historical, screen["naive"])
    values = []
    keys = (
        [f"hit_{i * 20}_fs" for i in range(1, 11)]
        + ["peak_nm", "rg_nm", "native", "near"]
        + [f"rmsf_{i}_nm" for i in range(1, 36)]
    )
    for i, key in enumerate(keys):
        values.append(
            dict(
                metric=key,
                reference=historical[:, i].mean(),
                direct=direct["stats"][:, i].mean(),
                screen=screen["stats"][:, i].mean(),
                uncorrected=screen["naive"][:, i].mean(),
            )
        )
    acceptable = bool(
        paired_report["passed"] and all(r["absolute_pass"] and r["noninferior"] for r in g)
    )
    zero = bool(acceptable and all(r["strict"] for r in g))
    result = dict(
        reference_hits=reference_hits,
        reference_n=1152,
        direct_hits=int(direct["vals"][..., 9].sum()),
        kept_hits=int(screen["vals"][..., 9].sum()),
        corrected_hits=int((screen["vals"][..., 9] * screen["w"]).sum()),
        total_launches=384,
        retained=192,
        weight_ess=float(screen["w"].sum() ** 2 / (screen["w"] ** 2).sum()),
        direct_steps=direct["steps"],
        screen_steps=screen["steps"],
        paired=paired_report,
        acceptable=acceptable,
        strict=zero,
    )
    account = direct["account"] + screen["account"]
    if dest:
        dest.mkdir(parents=True, exist_ok=False)
        table(dest / "gates.csv", g)
        table(dest / "metrics.csv", values)
        table(dest / "timing.csv", account)
        dump(dest / "decision.json", result)
    finished = perf_counter()
    if dest:
        common = (finished - t2) + (o - t_import)
        process = {
            a: sum(float(r["wall_s"]) for r in wall if r["method"] == a)
            for a in ("direct", "screen")
        }
        # Charge the controller's wall-clock overhead conservatively to each complete method.
        overhead = read(OUT / "completed.json")["elapsed_s"] - sum(process.values())
        assert overhead >= 0
        first = process["direct"] + overhead + common + (t1 - o)
        second = process["screen"] + overhead + common + (t2 - t1)
        halves = [
            float(
                next(r["wall_s"] for r in wall if r["method"] == "direct" and int(r["half"]) == i)
            )
            / float(
                next(r["wall_s"] for r in wall if r["method"] == "screen" and int(r["half"]) == i)
            )
            for i in range(2)
        ]
        prep = sum(float(r["wall_s"]) for r in rows(RAW / "costs.csv") if r["phase"] == "prepare")
        historical = read(RAW / "sealed.json")["wall_s"]
        totals = dict(
            python=sys.version.split()[0],
            numpy=np.__version__,
            arm_process_s=process,
            gpu_process_ratios=halves,
            controller_s=overhead,
            direct_read_score_s=t1 - o,
            screen_read_score_s=t2 - t1,
            common_analysis_s=common,
            direct_s=first,
            screen_s=second,
            ratio=first / second,
            legacy_water_preparation_s=prep,
            ratio_with_water=(first + prep) / (second + prep),
            legacy_c5_including_reference_s=historical,
            ratio_with_c5=(first + historical) / (second + historical),
            reached_100x=bool(zero and first / second >= 100),
        )
        dump(dest / "costs.json", totals)
        print(json_fmt(totals))
    selection, diagnostic = counterfactual(direct)
    if dest:
        table(dest / "diagnostic.csv", selection)
        dump(dest / "diagnostic.json", diagnostic)
        dump(
            dest / "manifest.json",
            dict(
                completed=digest(OUT / "completed.json"),
                code=digest(HERE / "score.py"),
                sources={p.name: digest(p) for p in sorted(dest.iterdir())},
            ),
        )
    return result, g, values, diagnostic


def json_fmt(d):
    import json

    return json.dumps(d, allow_nan=False)


def verify():
    audit = read(RESULT / "manifest.json")
    assert digest(OUT / "completed.json") == audit["completed"]
    assert digest(HERE / "score.py") == audit["code"]
    for name, sha in audit["sources"].items():
        assert digest(RESULT / name) == sha
    fresh, g, values, diag = analyze()
    for name, expected in (("gates.csv", g), ("metrics.csv", values)):
        for actual, row in zip(rows(RESULT / name), expected, strict=True):
            assert set(actual) == set(row)
            for k, val in row.items():
                if isinstance(val, (float, np.floating)):
                    np.testing.assert_allclose(float(actual[k]), val, rtol=1e-10, atol=1e-12)
                else:
                    assert str(val) == actual[k]
    assert read(RESULT / "decision.json") == fresh
    for k, x in diag.items():
        np.testing.assert_allclose(x, read(RESULT / "diagnostic.json")[k])
    cost = read(RESULT / "costs.json")
    wall = rows(OUT / "wall.csv")
    for arm in ("direct", "screen"):
        t = sum(float(r["wall_s"]) for r in wall if r["method"] == arm)
        assert t == cost["arm_process_s"][arm]
        t += cost["controller_s"] + cost["common_analysis_s"] + cost[arm + "_read_score_s"]
        np.testing.assert_allclose(cost[arm + "_s"], t)
    np.testing.assert_allclose(
        cost["controller_s"] + sum(cost["arm_process_s"].values()),
        read(OUT / "completed.json")["elapsed_s"],
    )
    for item, label in (
        ("legacy_water_preparation_s", "ratio_with_water"),
        ("legacy_c5_including_reference_s", "ratio_with_c5"),
    ):
        prep = cost[item]
        np.testing.assert_allclose(
            (cost["direct_s"] + prep) / (cost["screen_s"] + prep), cost[label]
        )
    assert cost["direct_s"] / cost["screen_s"] == cost["ratio"]
    assert cost["reached_100x"] == (fresh["strict"] and cost["ratio"] >= 100)
    print("Villin-002 verified", json_fmt(fresh))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        verify()
    else:
        print(json_fmt(analyze(RESULT)[0]))
