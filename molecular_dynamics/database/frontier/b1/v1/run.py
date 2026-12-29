"""Predict with frozen B1 settings. Synthetic keys are deliberately outside this interface."""

import argparse
import csv
import hashlib
import json
import platform
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
from experiment import clock, condition, duration

HERE = Path(__file__).resolve().parent
FRONT = HERE.parents[1]
VILLIN = FRONT / "internal/results/conformations.npz"
CONFIG = HERE / "protocol.json"
DECLINE = dict(valid_time=False, valid_population=False, valid_structure=False, valid_force=False)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False, ensure_ascii=False) + "\n")


def write_csv(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def simulated(path):
    with np.load(path) as z:
        for name in sorted({k.split("_")[0] for k in z.files}):
            data = {k: z[name + "_" + k] for k in ("geometry", "contacts")}
            ids = [f"{name}/{i}" for i in range(len(data["geometry"]))]
            yield name, ids, data, [f"x{i}" for i in range(data["geometry"].shape[-1])]


def actual():
    import features

    for domain, temp, data in features.real():
        ids = [f"sampling/{domain}/{temp}/{r}" for r in range(5)]
        yield f"{domain}_{temp}K", ids, data, list(features.names(domain, "geometry"))


def short_window(cfg):
    with np.load(VILLIN) as z:
        x = z["villin_refs"].astype(float)
    if x.shape != (2, 20, 35, 3) or not np.isfinite(x).all():
        raise ValueError("Villin layout")
    i, j = np.triu_indices(x.shape[2], k=4)
    contact = np.linalg.norm(x[:, :, i] - x[:, :, j], axis=-1) < 0.8
    ids = [f"internal/villin/ns_stock_{s}" for s in (101, 202)]
    if x.shape[1] >= cfg["min_frames_per_replica"] or len(ids) >= cfg["n_train"] + 3:
        raise ValueError("Revisit the short-window exclusion")
    return dict(
        case="villin",
        record_ids=ids,
        unit="ps",
        dt=50,
        first_time=50,
        last_time=1000,
        frames=20,
        decision="insufficient_data",
        failures=["replica_count", "window_length"],
        contact_changes_per_pair_interval=np.diff(contact, axis=1).mean(axis=(1, 2)).tolist(),
        model=None,
        lifetimes=[],
        **DECLINE,
    )


def run(out, observations):
    started = clock()
    stamp = datetime.now().astimezone().isoformat()
    cfg = json.loads(CONFIG.read_text())
    out.mkdir(parents=True, exist_ok=False)
    real = observations is None
    unit = "ns" if real else "tick"
    files = [
        HERE / f for f in ("protocol.json", "run.py", "modes.py", "visits.py", "experiment.py")
    ]
    if real:
        files += [
            HERE / "features.py",
            HERE / "inputs/audit.csv",
            VILLIN,
            FRONT / "sampling/observations.npz",
            FRONT / "sampling/source.csv",
            *sorted((HERE / "inputs").glob("*.npz")),
        ]
    else:
        files.append(HERE / "fixtures.py")
    inputs = {str(f.relative_to(FRONT)): digest(f) for f in files}
    if not real:
        inputs["synthetic_observations"] = digest(observations)
    panels = actual() if real else simulated(observations)
    cases, metrics, events, life, costs, series, summary = [], [], [], [], [], {}, []
    cut = cfg["n_train"]
    expected = cut + cfg["n_check_mdcath" if real else "n_check_synthetic"]
    used = set()
    for name, ids, data, names in panels:
        frames = data["geometry"].shape[1]
        if (
            len(set(ids)) != expected
            or len(ids) != expected
            or used.intersection(ids)
            or frames < cfg["min_frames_per_replica"]
            or (real and frames != 400)
            or len(names) != data["geometry"].shape[2]
            or any(x.ndim != 3 or x.shape[:2] != (expected, frames) for x in data.values())
        ):
            raise ValueError(f"wrong panel shape or repeated record IDs for {name}")
        used.update(ids)
        first, variants, timings, failed, unstable = condition(data, cfg)
        ok = not failed and not unstable
        decision = ("candidate" if real else "two_state") if ok else "continuous_only"
        if first["model"] is None:
            decision = "insufficient_data"
        series[name + "_q"] = first["q"]
        series[name + "_labels"] = first["labels"]
        metrics.extend(dict(case=name, unit=unit, **v) for v in variants)
        costs.extend(dict(case=name, **v) for v in timings)
        life.extend(dict(case=name, unit=unit, **s) for s in first["life"])
        for rid, log in zip(ids[cut:], first["logs"], strict=True):
            for index, event in enumerate(log):
                events.append(dict(case=name, record_id=rid, unit=unit, visit=index, **event))
        cases.append(
            dict(
                case=name,
                fit=ids[:cut],
                held_out=ids[cut:],
                frames=frames,
                dt=1,
                unit=unit,
                decision=decision,
                failed=failed,
                unstable=unstable,
                **DECLINE,
                feature_order=names,
                model=first["model"],
                lifetimes=first["life"],
            )
        )
        s, t = first["life"]
        summary.append(
            dict(
                case=name,
                unit=unit,
                decision=decision,
                rho=variants[0]["mean_rho"],
                coverage=variants[0]["coverage"],
                primary_failures=variants[0]["failures"],
                failed="|".join(failed),
                unstable="|".join(unstable),
                min_boundary_iou=min(
                    v["iou"]
                    for v in variants
                    if v["variant"] in ("inner", "outer", "exit_early", "exit_late")
                ),
                dwell_0=s["dwell"],
                dwell_1=t["dwell"],
                ratio_low_0=s["ratio_low"],
                ratio_low_1=t["ratio_low"],
                return_replicas_0=s["n_return_replicas"],
                return_replicas_1=t["n_return_replicas"],
            )
        )
    if real:
        begin = clock()
        if len(cases) != 25:
            raise ValueError("mdCATH needs all 25 conditions")
        cases.append(short_window(cfg))
        costs.append(dict(case="villin", stage="eligibility", **duration(begin)))
    write_json(
        out / "states.json",
        dict(
            protocol=cfg,
            role="diagnostics_only",
            missing_label=-1,
            formula="q = observations[feature_order] @ weight + offset",
            cases=cases,
        ),
    )
    write_csv(out / "lifetimes.csv", life)
    write_csv(out / "variants.csv", metrics)
    write_csv(out / "events.csv", events)
    write_csv(out / "summary.csv", summary)
    write_csv(out / "costs.csv", costs)
    np.savez_compressed(out / "projections.npz", **series)
    freeze = {f.name: digest(f) for f in sorted(out.iterdir())}
    write_json(
        out / "freeze.json",
        dict(
            start=stamp,
            python=sys.version.split()[0],
            numpy=np.__version__,
            platform=platform.platform(),
            hardware=platform.machine(),
            inputs=inputs,
            files=freeze,
            gpu_hours=0,
            failed_retries=0,
            cost_currency=None,
            bytes=sum(f.stat().st_size for f in out.iterdir()),
            **duration(started),
        ),
    )
    print(
        out.name,
        len(cases),
        "panels",
        sum(not v["failed"] and not v["unstable"] for v in summary),
        "passed",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--observations", type=Path)
    group.add_argument("--real", action="store_true")
    args = parser.parse_args()
    run(args.output, args.observations)
