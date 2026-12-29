"""Replay the v1 gate without fitting to the held replicas."""

import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v1"))
import experiment as exp  # noqa:E402
import features  # noqa:E402
import modes  # noqa:E402
import reproduce  # noqa:E402
import run  # noqa:E402


def read(path):
    return json.loads(path.read_text())


def check(b, msg):
    if not b:
        raise ValueError(msg)


def extra_data():
    base = HERE / "external"
    plan = read(base / "plan.json")
    for domain in plan["domains"]:
        path = base / "inputs" / (domain + ".npz")
        log = read(path.with_suffix(".json"))
        check(
            run.digest(path) == log["archive_sha256"]
            and log["extraction"] == run.digest(base / "extract_input.py")
            and log["plan"] == run.digest(base / "plan.json"),
            domain,
        )
        with np.load(path) as z:
            check(
                z["replicas"].tolist() == list(range(5))
                and z["frames"].tolist() == list(range(400))
                and z["temperatures"].tolist() == plan["temperature_K"],
                "axes",
            )
            x = z["geometry"] / features.scales()
            bits = np.unpackbits(z["contacts"], axis=-1, count=z["ij"].shape[1])
            for t, temp in enumerate(plan["temperature_K"]):
                yield (
                    f"{domain}_{temp}K",
                    dict(geometry=x[t], contacts=bits[t].astype(float)),
                    {
                        "feature_order": features.geometry_names(int(z["n"])),
                        "source": domain + ".npz",
                        "sha256": log["archive_sha256"],
                    },
                )


def shift_test(data, first, cfg, plan):
    raw = data["contacts"]
    model = modes.fit(raw[:2], "tica", 4, cfg["rank"], cfg["ridge"])
    q = modes.project(raw[2:], model)
    y = exp.measure(q, model, cfg["primary"], cfg)[0]
    base = first["labels"]
    actual = modes.overlap(base, y)
    rng = np.random.default_rng(plan["seed"])
    shifts = rng.integers(0, y.shape[1], size=(plan["shift_trials"], len(y), 1))
    indices = (np.arange(y.shape[1]) + shifts) % y.shape[1]
    other = np.take_along_axis(y[None, :, :], indices, axis=2)

    def score(side, match):
        a, b = base == side, other == match
        return (a & b).sum((1, 2)) / np.maximum(1, (a | b).sum((1, 2)))

    null = np.maximum(np.minimum(score(0, 0), score(1, 1)), np.minimum(score(0, 1), score(1, 0)))
    p = (1 + int((null >= actual).sum())) / (1 + len(null))
    return dict(observed_iou=actual, null95=float(np.quantile(null, 0.95)), shift_p=p)


def evaluate(panels, base, out, local=False):
    reproduce.integrity()
    out.mkdir(parents=True, exist_ok=False)
    started = exp.clock()
    plan = read(base / "plan.json")
    cfg = read(run.CONFIG)
    panels = list(panels)
    all_cases, summary, lifetimes, variants, costs, splits, events = [], [], [], [], [], [], []
    arrays = {}
    for name, data, meta in panels:
        check(all(v.shape[:2] == (5, 400) and np.isfinite(v).all() for v in data.values()), name)
        passed = 0
        for pair in itertools.combinations(range(5), 2):
            start = exp.clock()
            held = [r for r in range(5) if r not in pair]
            idx = [*pair, *held]
            first, reports, _, rejected, unstable = exp.condition(
                {k: v[idx] for k, v in data.items()}, cfg
            )
            ok = not rejected and not unstable
            passed += int(ok)
            split = dict(case=name, fit="|".join(map(str, pair)), check="|".join(map(str, held)))
            if pair == (0, 1):
                main = first
                primary = reports[0]
                original = ok
                fail, drift = rejected, unstable
                variants.extend(dict(case=name, **v) for v in reports)
                lifetimes.extend(dict(case=name, unit="ns", **v) for v in main["life"])
                for r, trace in zip(held, main["logs"], strict=True):
                    events.extend(
                        dict(case=name, replica=r, visit=i, unit="ns", **v)
                        for i, v in enumerate(trace)
                    )
                arrays[name + "_q"] = main["q"]
                arrays[name + "_labels"] = main["labels"]
            splits.append(
                dict(
                    **split,
                    primary=reports[0]["passed"],
                    passed=ok,
                    reasons="|".join(rejected),
                    unstable="|".join(unstable),
                )
            )
            costs.append(dict(**split, **exp.duration(start)))
        returns = min(r["n_return_replicas"] for r in main["life"])
        robust = original and passed >= 8
        extra = {}
        if local:
            extra = shift_test(data, main, cfg, plan)
            extra["familywise_p"] = min(1.0, extra["shift_p"] * len(panels))
            robust = robust and returns == 3 and extra["familywise_p"] <= 0.05
        decision = (
            ("local_switch" if local else "replicate_candidate") if robust else "continuous_only"
        )
        row = dict(
            case=name,
            decision=decision,
            rho=primary["mean_rho"],
            coverage=primary["coverage"],
            primary=primary["passed"],
            original=original,
            passed_splits=passed,
            min_return_replicas=returns,
            failed="|".join(fail),
            unstable="|".join(drift),
            **extra,
        )
        summary.append(row)
        all_cases.append(
            dict(
                **row,
                **meta,
                model=main["model"],
                lifetimes=main["life"],
                fit=[0, 1],
                held_out=[2, 3, 4],
                unit="ns",
                dt=1,
                **run.DECLINE,
            )
        )
    for filename, rows in (
        ("summary", summary),
        ("lifetimes", lifetimes),
        ("variants", variants),
        ("costs", costs),
        ("splits", splits),
        ("events", events),
    ):
        run.write_csv(out / (filename + ".csv"), rows)
    np.savez_compressed(out / "projections.npz", **arrays)
    run.write_json(
        out / "states.json", dict(plan=plan, v1=cfg, role="diagnostics_only", cases=all_cases)
    )
    run.write_json(
        out / "freeze.json",
        dict(
            plan=run.digest(base / "plan.json"),
            code=run.digest(Path(__file__)),
            v1=run.digest(HERE.parent / "v1/LOCK.sha256"),
            gpu_hours=0,
            outputs={p.name: run.digest(p) for p in sorted(out.iterdir())},
            **exp.duration(started),
        ),
    )
    print(
        plan.get("run", plan.get("id")),
        len(summary),
        "panels",
        sum(r["original"] for r in summary),
        "pass initial joint",
        sum(r["decision"] != "continuous_only" for r in summary),
        "retained",
    )


if __name__ == "__main__":
    evaluate(extra_data(), HERE / "external", Path(sys.argv[1]))
