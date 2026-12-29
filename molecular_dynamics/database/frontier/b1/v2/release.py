"""Join v1 and v2 without turning diagnostic visit labels into training targets."""

import csv
import platform
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from panels import HERE, check, exp, read, reproduce, run

V1 = HERE.parent / "v1"
STAMP = "results/2026-12-29"
BATCHES = {
    "original": V1 / STAMP / "03-md",
    "external": HERE / "external" / STAMP / "B1-EXT-01",
    "site": HERE / "local" / STAMP / "B1-LOC-01",
}
ARCHIVE = HERE / STAMP / "B1-v2"


def rows(p):
    with p.open() as stream:
        return list(csv.DictReader(stream))


def audit_batch(kind, folder):
    log = read(folder / "freeze.json")
    if kind != "original":
        check(
            log["code"] == run.digest(HERE / "panels.py")
            and log["plan"] == run.digest(folder.parents[2] / "plan.json")
            and log["v1"] == run.digest(V1 / "LOCK.sha256"),
            kind,
        )
    for f, h in log["files" if kind == "original" else "outputs"].items():
        check(run.digest(folder / f) == h, f)
    if kind == "original":
        report = read(folder.parent / "04-resplit/log.json")
        check(
            run.digest(folder.parent / "04-resplit/splits.csv") == report["files"]["splits.csv"],
            "resplit log",
        )


def diagnostic(q, cfg):
    spec = cfg["primary"]
    check(q.shape == (3, 400) and np.isfinite(q).all(), "held axes")
    lab, logs, three, pr = exp.measure(q, True, spec, cfg)
    one = exp.measure(q, True, spec | {"span": 0}, cfg)[2]
    delta = {}
    for k, (a, b) in enumerate(zip(one, three, strict=True)):
        x, y = a["dwell"], b["dwell"]
        delta[f"one_{k}"] = x
        delta[f"three_{k}"] = y
        delta[f"ratio_{k}"] = min(x, y) / max(x, y) if x and y else None
    stable = all(delta[f"ratio_{k}"] is not None and delta[f"ratio_{k}"] >= 0.5 for k in range(2))
    result = dict(
        rho4=pr["mean_rho"],
        rho4_min=pr["min_rho"],
        rho4_max=pr["max_rho"],
        coverage=pr["coverage"],
        primary=pr["passed"],
        reasons=pr["failures"],
        raw_crossings=pr["raw_crossings"],
        confirmed_crossings=pr["confirmed_crossings"],
        **delta,
        stable_confirmation=stable,
    )
    return result, lab, logs, three


def site_summary(held, name, labels):
    x = held[name]
    result = {}
    for k in (0, 1):
        v = x[labels == k, :2]
        mean = v.mean(0) if len(v) else np.zeros(2)
        length = float(np.linalg.norm(mean))
        result[f"n_{k}"] = len(v)
        result[f"mean_deg_{k}"] = float(np.degrees(np.arctan2(*mean))) if length > 1e-8 else None
        result[f"resultant_{k}"] = length
    return result


def flatten(v):
    return "|".join(v) if isinstance(v, list) else v


def build(dest):
    start = exp.clock()
    reproduce.integrity()
    cfg = read(run.CONFIG)
    arrays, items, sites, summary, details, lifetimes, events, counts = (
        {},
        {},
        [],
        [],
        [],
        [],
        [],
        {},
    )
    check(
        run.digest(HERE / "local/inputs/held.npz")
        == read(HERE / "local/inputs/held.json")["sha256"],
        "site archive",
    )
    for kind, folder in BATCHES.items():
        t0 = exp.clock()
        audit_batch(kind, folder)
        local = kind == "site"
        cases = read(folder / "states.json")["cases"]
        if kind == "original":
            short = cases.pop()
            check(short["decision"] == "insufficient_data", "Villin")
            splits = rows(folder.parent / "04-resplit/splits.csv")
        else:
            splits = rows(folder / "splits.csv")
        variants = rows(folder / "variants.csv")
        check(len(splits) == len(cases) * 10 and len(variants) == len(cases) * 13, "coverage")
        with (
            np.load(folder / "projections.npz") as z,
            np.load(HERE / "local/inputs/held.npz") as held,
        ):
            for item in cases:
                name = item["case"]
                check(
                    item["decision"] == "continuous_only"
                    and all(item[k] is False for k in run.DECLINE),
                    name,
                )
                q = z[name + "_q"]
                metrics, lab, logs, life = diagnostic(q, cfg)
                check(
                    np.array_equal(lab, z[name + "_labels"]) and life == item["lifetimes"],
                    name + " visits",
                )
                trials = [s for s in splits if s["case"] == name]
                check(len({s["fit"] for s in trials}) == 10 and trials[0]["fit"] == "0|1", "split")
                ok = "passes_all" if kind == "original" else "passed"
                passed = sum(s[ok] == "True" for s in trials)
                check(
                    trials[0][ok] == "False"
                    and (trials[0]["primary"] == "True") == metrics["primary"],
                    name + " primary",
                )
                rep = {v["variant"]: v for v in variants if v["case"] == name}
                check(len(rep) == 13 and rep["shuffle"]["passed"] == "False", name + " control")
                common = dict(
                    case=name,
                    batch=kind,
                    unit="ns",
                    **metrics,
                    primary_and_sensitivity=trials[0][ok] == "True",
                    passed_splits=passed,
                    pca_pass=rep["pca"]["passed"] == "True",
                    vamp_pass=rep["vamp"]["passed"] == "True",
                    alternate_iou=rep["contacts"]["iou"],
                    failed=flatten(item["failed"]),
                    unstable=flatten(item["unstable"]),
                    decision=item["decision"],
                )
                if local:
                    sites.append(
                        dict(
                            **common,
                            **site_summary(held, name, lab),
                            p_shift=item["shift_p"],
                            p_adjusted=item["familywise_p"],
                            min_return_replicas=item["min_return_replicas"],
                        )
                    )
                    continue
                domain, temp = name.split("_")
                check(name not in items, "duplicate")
                obj = dict(item)
                if kind == "external":
                    ids = [f"{domain}.h5#/{domain}/{temp[:-1]}/{i}/coords" for i in range(5)]
                    obj.update(
                        fit=ids[:2],
                        held_out=ids[2:],
                        frames=400,
                        failed=obj["failed"].split("|") if obj["failed"] else [],
                        unstable=obj["unstable"].split("|") if obj["unstable"] else [],
                    )
                check(len(set(obj["fit"] + obj["held_out"])) == 5, "overlap")
                obj.update(
                    batch=kind,
                    projection_key=name,
                    confirmation_stable=metrics["stable_confirmation"],
                    passed_splits=passed,
                )
                items[name] = obj
                arrays[name] = q
                summary.append(common)
                lifetimes.extend(dict(case=name, unit="ns", **r) for r in life)
                for rid, log in zip(obj["held_out"], logs, strict=True):
                    events.extend(
                        dict(case=name, record_id=rid, unit="ns", visit=j, **r)
                        for j, r in enumerate(log)
                    )
            check(
                len(rows(folder / "events.csv"))
                == sum(sum(life["n_events"] for life in item["lifetimes"]) for item in cases),
                "events",
            )
        details.append(dict(batch=kind, **exp.duration(t0)))
        counts[kind] = len(cases)
    check(counts == {"original": 25, "external": 20, "site": 36}, "missing data")
    check(set(Counter(n.split("_")[0] for n in items).values()) == {5}, "domain grid")
    dest.mkdir(parents=True, exist_ok=False)
    for f, table in [
        ("summary", summary),
        ("local", sites),
        ("lifetimes", lifetimes),
        ("events", events),
        ("costs", details),
    ]:
        run.write_csv(dest / (f + ".csv"), table)
    np.savez_compressed(dest / "continuous.npz", **arrays)
    run.write_json(
        dest / "states.json",
        dict(
            version="B1-v2",
            date="2026-12-29",
            protocol=cfg,
            role="diagnostic_only",
            **run.DECLINE,
            grid=dict(conditions=45, trajectories=225, held=135, frames_per_replica=400, dt_ns=1),
            projection=dict(
                file="continuous.npz",
                sha256=run.digest(dest / "continuous.npz"),
                axes=["held_out", "frame"],
                unit="dimensionless",
                scope="one projection per domain and temperature",
            ),
            cases=[*items.values(), short],
            local_file="local.csv",
            local_role="diagnostics_only",
        ),
    )
    run.write_json(
        dest / "audit.json",
        dict(
            batches=counts,
            role="no_physical_labels",
            code=run.digest(Path(__file__)),
            v1=run.digest(V1 / "LOCK.sha256"),
            panels=run.digest(HERE / "panels.py"),
            sources={k: run.digest(p / "freeze.json") for k, p in BATCHES.items()},
            outputs={p.name: run.digest(p) for p in sorted(dest.iterdir())},
            gpu_hours=0,
            python=platform.python_version(),
            numpy=np.__version__,
            **exp.duration(start),
        ),
    )
    for group in [summary, sites]:
        print(
            len(group),
            "panels",
            sum(v["primary"] for v in group),
            "primary",
            sum(v["stable_confirmation"] for v in group),
            "stable",
            sum(v["stable_confirmation"] and v["primary"] for v in group),
            "both",
        )
    print(len(lifetimes), "side records", len(events), "events")


if __name__ == "__main__":
    build(Path(sys.argv[1]))
