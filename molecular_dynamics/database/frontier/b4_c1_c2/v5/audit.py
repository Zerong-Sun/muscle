"""V5 CPU replay with the V2 metrics and simultaneous confidence limits."""

# ruff: noqa: E402
from time import perf_counter

START = perf_counter()

import argparse
import json
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import experiment as exp
import numpy as np

RESULT = exp.HERE / "analysis"


def metrics(out):
    # A private import instance keeps V2 source and V2 runtime globals unchanged.
    spec = spec_from_file_location("v5_metrics", exp.V2 / "score.py")
    v2 = module_from_spec(spec)
    spec.loader.exec_module(v2)
    v2.ROOT = exp.ROOT
    v2.OUT = out
    v2.velocity_seed = exp.velocity_seed
    v2.select = exp.select
    return v2


def check_initial(out, arm, initial):
    observed = {}
    for half in (0, 1):
        for r in exp.rows(out / f"{arm}-{half}/runs.csv"):
            key = tuple(int(r[k]) for k in ("block", "water", "draw"))
            assert key not in observed
            observed[key] = r
    assert observed.keys() == initial.keys()
    return {
        k: sum(row[k] != observed[key][k] for key, row in initial.items())
        for k in ("seed", "pos", "v_hash", "state")
    }


def increment(v2, screen, ref):
    prefix = screen["x"][:, :, :, :4]
    filled = np.concatenate((prefix, np.repeat(prefix[:, :, :, -1:], 6, axis=3)), axis=3)
    base = v2.indicators(filled.reshape(-1, 10, 35, 3), ref).reshape(48, 2, 4, 49)
    # The mask excludes every unobserved suffix. The known prefix contributes
    # once even when its descendant is not selected.
    weights = screen["w"] / 4
    assert (np.sort(screen["w"], axis=2) == [0, 0, 2, 2]).all()
    result = base.mean((1, 2)) + v2.block_mean(screen["vals"] - base, weights)
    np.testing.assert_allclose(result[:, :4], base.mean((1, 2))[:, :4])
    return result


def audit(out, dest=None):
    if not __debug__:
        raise ValueError("enable assertion checks")
    v2 = metrics(out)
    packet = exp.read(out / "completed.json")
    for name in ("freeze.json", "environment.json", "wall.csv"):
        assert exp.digest(out / name) == packet["files"][name]
    frozen = exp.read(out / "freeze.json")
    assert frozen["source"] == exp.sources() and frozen["root"] == exp.ROOT
    machine = exp.read(out / "environment.json")
    assert machine["initial"] == exp.digest(out / "initial.csv")
    source = exp.read(exp.RAW / "models.json")["systems"]["explicit"]
    assert (
        machine["system"] == source["system_hash"] and machine["hardware"] == source["properties"]
    )
    initial = {}
    for row in exp.rows(out / "initial.csv"):
        key = tuple(int(row[k]) for k in ("block", "water", "draw"))
        assert key not in initial and int(row["seed"]) == exp.velocity_seed(key[0], key[2])
        assert np.isfinite(float(row["energy"]))
        initial[key] = row
    assert set(initial) == {(b + 24, w, j) for b, w, j in np.ndindex(48, 2, 4)}
    wall = exp.rows(out / "wall.csv")
    assert [(r["method"], int(r["half"])) for r in wall] == list(exp.ORDER)
    exp.validate(True)
    ref = np.load(exp.RAW / "start.npz")["explicit"][v2.ca_index()]
    target, hits = v2.reference(ref)
    t0 = perf_counter()
    direct = v2.load_arm("direct", ref, wall)
    mismatch = {"direct": check_initial(out, "direct", initial)}
    t1 = perf_counter()
    screen = v2.load_arm("screen", ref, wall)
    mismatch["screen"] = check_initial(out, "screen", initial)
    estimator = increment(v2, screen, ref)
    t2 = perf_counter()
    assert direct["steps"] == 38400 and screen["steps"] == 26880
    physical = v2.paired(direct, screen)
    g = v2.gates(direct["stats"], estimator, target, screen["stats"])
    for item in g:
        item["without_increment"] = item.pop("uncorrected")
    ok = physical["passed"] and all(not any(z.values()) for z in mismatch.values())
    good = bool(ok and all(d["absolute_pass"] and d["noninferior"] for d in g))
    verdict = dict(
        reference_hits=hits,
        direct_hits=int(direct["vals"][..., 9].sum()),
        retained_hits=int(screen["vals"][..., 9].sum()),
        direct_steps=direct["steps"],
        screen_steps=screen["steps"],
        physical=physical,
        initial_mismatches=mismatch,
        all_pairs_match=bool(ok),
        acceptable=good,
        strict=bool(good and all(d["strict"] for d in g)),
    )
    columns = (
        [f"hit_{20 * i}_fs" for i in range(1, 11)]
        + ["peak_nm", "rg_nm", "native", "near"]
        + [f"rmsf_{i}_nm" for i in range(1, 36)]
    )
    fields = dict(
        reference=target,
        direct=direct["stats"],
        screen=estimator,
        without_increment=screen["stats"],
    )
    vals = [
        dict(metric=col, **{k: v[:, i].mean() for k, v in fields.items()})
        for i, col in enumerate(columns)
    ]
    tables = {
        "gates.csv": g,
        "metrics.csv": vals,
        "timing.csv": direct["account"] + screen["account"],
    }
    if dest is not None:
        dest.mkdir(parents=True, exist_ok=False)
        for name, table in tables.items():
            exp.table(dest / name, table)
        exp.dump(dest / "decision.json", verdict)
        common = (t0 - START) + (perf_counter() - t2)
        times = costs(packet, wall, common, t1 - t0, t2 - t1, verdict)
        exp.dump(dest / "costs.json", times)
        exp.dump(
            dest / "manifest.json",
            dict(
                script=exp.digest(Path(__file__)),
                completed=exp.digest(out / "completed.json"),
                files={p.name: exp.digest(p) for p in sorted(dest.iterdir())},
            ),
        )
        print(json.dumps(times))
    return verdict, tables


def costs(packet, wall, common, dtime, stime, verdict):
    elapsed = {
        k: [float(row["wall_s"]) for row in wall if row["method"] == k]
        for k in ("direct", "screen")
    }
    shared = packet["elapsed_s"] - sum(sum(t) for t in elapsed.values())
    assert shared >= packet["initial_s"] > 0
    a = sum(elapsed["direct"]) + shared + common + dtime
    b = sum(elapsed["screen"]) + shared + common + stime
    assert (
        exp.digest(exp.RAW / "costs.csv")
        == exp.read(exp.RAW / "sealed.json")["sha256"]["costs.csv"]
    )
    water = sum(
        float(r["wall_s"]) for r in exp.rows(exp.RAW / "costs.csv") if r["phase"] == "prepare"
    )
    c5 = exp.read(exp.RAW / "sealed.json")["wall_s"]
    return dict(
        cold_process_s=elapsed,
        process_ratios=[x / y for x, y in zip(elapsed["direct"], elapsed["screen"], strict=True)],
        preparation_s=packet["initial_s"],
        controller_s=shared - packet["initial_s"],
        common_analysis_s=common,
        direct_analysis_s=dtime,
        screen_analysis_s=stime,
        direct_s=a,
        screen_s=b,
        ratio=a / b,
        water_s=water,
        ratio_with_water=(a + water) / (b + water),
        c5_s=c5,
        ratio_with_c5=(a + c5) / (b + c5),
        reached_100x=bool(verdict["strict"] and a / b >= 100),
    )


def verify(out=exp.OUT, result=RESULT):
    audit_log = exp.read(result / "manifest.json")
    assert audit_log["completed"] == exp.digest(out / "completed.json")
    assert audit_log["script"] == exp.digest(Path(__file__))
    for k, v in audit_log["files"].items():
        assert exp.digest(result / k) == v
    decision, tables = audit(out)
    assert decision == exp.read(result / "decision.json")
    for name, expected in tables.items():
        for observed, row in zip(exp.rows(result / name), expected, strict=True):
            assert row.keys() == observed.keys()
            for k, v in row.items():
                if isinstance(v, (float, np.floating)):
                    np.testing.assert_allclose(float(observed[k]), v, atol=1e-12, rtol=1e-10)
                else:
                    assert observed[k] == str(v)
    t = exp.read(result / "costs.json")
    assert t == costs(
        exp.read(out / "completed.json"),
        exp.rows(out / "wall.csv"),
        t["common_analysis_s"],
        t["direct_analysis_s"],
        t["screen_analysis_s"],
        decision,
    )
    return decision


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--src", type=Path, default=exp.OUT)
    cli.add_argument("--dest", type=Path, default=RESULT)
    args = cli.parse_args()
    print(json.dumps(verify(args.src, args.dest) if args.check else audit(args.src, args.dest)[0]))
