"""Frozen B1 projections on existing 1kwgA03 tails. No new replicas and no release."""

import argparse
import csv
import json
import math
import platform
import sys
from datetime import datetime
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
V1 = BASE.parents[1] / "v1"
MD = V1 / "results/2026-12-29/03-md"
INPUT = BASE / "inputs"
DOMAIN = "1kwgA03"
REPS = (2, 3, 4)
TEMPS = (320, 348)
sys.path.insert(0, str(V1))
import experiment as ex  # noqa: E402
import features as f  # noqa: E402
import modes  # noqa: E402
import visits  # noqa: E402


def read(p):
    return json.loads(p.read_text())


def table(p):
    with p.open() as stream:
        return list(csv.DictReader(stream))


def write(p, rows):
    with p.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def validate_inputs():
    meta = read(INPUT / "source.json")
    for line in (V1 / "LOCK.sha256").read_text().splitlines():
        sha, name = line.split("  ")
        f.require(f.checksum(V1 / name) == sha, name)
    for root, files in [(INPUT, meta["outputs"]), (MD, read(MD / "freeze.json")["files"])]:
        for name, sha in files.items():
            f.require(f.checksum(root / name) == sha, name)
    for path, sha in [
        (BASE / "PROTOCOL.md", meta["protocol"]),
        (BASE / "extract.py", meta["code"]),
    ]:
        f.require(f.checksum(path) == sha, path)
    return meta


def extend(data, extra, temp, alt):
    tracks = []
    for rid in REPS:
        prefix = f"t{temp}_r{rid}_"
        x = extra[prefix + "geometry"].copy()
        if alt:
            x[:, -8:] = extra[prefix + "alt"]
        tail = {"geometry": x / f.scales(), "contacts": extra[prefix + "contacts"]}
        tracks.append({k: np.concatenate([v[rid], tail[k]]) for k, v in data.items()})
    return tracks


def fit_variants(data, cfg, case):
    # Only v1 train ordinals 0:400 from r0 and r1. Keep the original primary coefficients.
    models = {}
    for name, change in {"primary": {}, **cfg["sensitivity"], **cfg["comparators"]}.items():
        spec = cfg["primary"] | change
        dt = spec["stride"]
        x = data[spec["feature"]][:2, ::dt]
        if change.keys() & {"lag", "method", "feature", "stride"}:
            model = modes.fit(x, spec["method"], spec["lag"] // dt, cfg["rank"], cfg["ridge"])
        else:
            model = case["model"]
        models[name] = (spec, model)
    return models


def classify(tracks, models, cfg, n):
    reports, life, failed, unstable = [], [], [], []
    for variant, (spec, model) in models.items():
        dt = spec["stride"]
        x = np.stack([trace[spec["feature"]][:n:dt] for trace in tracks])
        q = modes.project(x, model)
        if spec.get("shuffle"):
            rng = np.random.default_rng(20261229)
            q = np.stack([rng.permutation(row) for row in q])
        labels, _, stats, report = ex.measure(q, model, spec, cfg)
        if variant == "primary":
            primary = labels
            if not report["passed"]:
                failed.append(variant)
        iou = modes.overlap(primary[:, ::dt], labels)
        if variant in cfg["sensitivity"]:
            if not report["passed"]:
                failed.append(variant)
            boundary = cfg["sensitivity"][variant].keys() & {"core", "buffer"}
            if iou < cfg["limits"]["min_iou_boundary" if boundary else "min_iou_other"]:
                unstable.append(variant)
        if variant == "shuffle" and report["passed"]:
            failed.append("shuffle_passed")
        life.extend(dict(variant=variant, **v) for v in stats)
        reports.append(dict(variant=variant, iou=iou, **report))
    return reports, life, failed, unstable


def visit_delta(before, after, cut, n):
    # Visit identities are unique by start and side; no connection across replicas.
    old = before[-1] if before and before[-1]["right_censored"] else None
    carried = None
    if old is not None:
        carried = next(
            e for e in after if e["start"] == old["start"] and e["state"] == old["state"]
        )
        f.require(carried["stop"] >= cut, "exit earlier than the observed prefix")
    new = [e for e in after if e["confirmed"] >= cut]
    previous = before[-1]["state"] if before else None
    crossings = 0
    for e in new:
        crossings += int(previous is not None and previous != e["state"])
        previous = e["state"]
    visible = carried is not None and not carried["right_censored"]
    return dict(
        extra_frames=n - cut,
        previous_censored_state=old["state"] if old else None,
        original_lower_ns=old["duration"] if old else None,
        original_exit_seen=visible if old else None,
        exit_ordinal=carried["stop"] if visible else None,
        revised_duration_ns=carried["duration"] if carried else None,
        confirmations=len(new),
        pending_backfills=sum(e["start"] < cut for e in new),
        switches=crossings,
        revisits=sum(int(e["revisit"]) for e in new),
        exits=sum(not e["right_censored"] and e["stop"] >= cut for e in after),
        last_censored_state=after[-1]["state"] if after and after[-1]["right_censored"] else None,
    )


def analyze_trace(trace, model, spec, expected, tag):
    dt = spec["stride"]
    cut = len(expected)
    q = modes.project(trace["geometry"], model)
    np.testing.assert_allclose(q[:cut], expected, atol=1e-10, rtol=1e-10)
    args = (spec["core"], spec["buffer"], 1 + math.ceil(spec["span"] / dt), dt)
    prefix, before = visits.label(q[:cut], *args)
    labels, after = visits.label(q, *args)
    delta = visit_delta(before, after, cut, len(q))
    events = [dict(**tag, **v) for v in after if v["stop"] >= cut]
    points = [
        dict(**tag, ordinal=i, q=float(q[i]), label=int(labels[i])) for i in range(cut, len(q))
    ]
    return dict(**tag, **delta), events, points, prefix, labels


def check_v1(reports, case, failed, unstable):
    f.require(failed == case["failed"] and unstable == case["unstable"], "v1 failed configurations")
    old = [r for r in table(MD / "variants.csv") if r["case"] == case["case"]]
    for result, reference in zip(reports, old, strict=True):
        for name, value in result.items():
            ref = reference[name]
            if isinstance(value, float):
                f.require(math.isclose(value, float(ref), rel_tol=1e-9, abs_tol=1e-10), name)
            else:
                f.require(("" if value is None else str(value)) == ref, name)


def main(out):
    start = datetime.now().astimezone().isoformat()
    begin = ex.clock()
    meta = validate_inputs()
    archive = read(MD / "states.json")
    cfg = archive["protocol"]
    cases = {c["case"]: c for c in archive["cases"]}
    out.mkdir(parents=True, exist_ok=False)
    decisions, life, variants, changes, events, points, costs = [], [], [], [], [], [], []
    originals = {t: d for domain, t, d in f.real() if domain == DOMAIN and t in TEMPS}
    with np.load(INPUT / "tails.npz") as extra, np.load(MD / "projections.npz") as frozen:
        for temp in TEMPS:
            name = f"{DOMAIN}_{temp}K"
            case = cases[name]
            ids = [f"sampling/{DOMAIN}/{temp}/{r}" for r in range(5)]
            f.require(ids == case["fit"] + case["held_out"], "record order")
            f.require(case["feature_order"] == f.names(DOMAIN, "geometry"), "feature order")
            data = originals[temp]
            t0 = ex.clock()
            models = fit_variants(data, cfg, case)
            costs.append(dict(temp_K=temp, stage="v1_models", **ex.duration(t0)))
            labels = {}
            for scope in ("original", "extended", "tail_sasa"):
                t0 = ex.clock()
                tracks = extend(data, extra, temp, scope == "tail_sasa")
                lengths = [len(x["geometry"]) for x in tracks]
                f.require(lengths == [meta["inventory"][str(temp)][str(r)] for r in REPS], "length")
                n = f.FRAMES if scope == "original" else min(lengths)
                reports, stats, failed, unstable = classify(tracks, models, cfg, n)
                tag = dict(temp_K=temp, window=scope, common_frames=n)
                if scope == "original":
                    check_v1(reports, case, failed, unstable)
                else:
                    for i, r in enumerate(REPS):
                        key = dict(temp_K=temp, window=scope, replica=r, record_id=ids[r])
                        info, ev, pts, prefix, all_y = analyze_trace(
                            tracks[i], case["model"], cfg["primary"], frozen[name + "_q"][i], key
                        )
                        np.testing.assert_array_equal(prefix, frozen[name + "_labels"][i])
                        if scope == "extended":
                            labels[r] = all_y
                        info["changed_vs_extended"] = int(np.count_nonzero(labels[r] != all_y))
                        changes.append(info)
                        events.extend(ev)
                        points.extend(pts)
                decisions.append(
                    dict(
                        **tag,
                        failed="|".join(failed),
                        unstable="|".join(unstable),
                        passes_all=not failed and not unstable,
                        additional_replicas=0,
                        decision=case["decision"],
                        valid_time=False,
                        valid_population=False,
                    )
                )
                life.extend(dict(**tag, **row) for row in stats)
                variants.extend(dict(**tag, **row) for row in reports)
                costs.append(dict(temp_K=temp, stage=scope, **ex.duration(t0)))
    for key, rows in [
        ("decisions", decisions),
        ("lifetimes", life),
        ("variants", variants),
        ("continuations", changes),
        ("events", events),
        ("points", points),
        ("costs", costs),
    ]:
        write(out / (key + ".csv"), rows)
    log = dict(
        start=start,
        python=platform.python_version(),
        numpy=np.__version__,
        code=f.checksum(Path(__file__)),
        input=f.checksum(INPUT / "source.json"),
        v1_sha256=f.checksum(MD / "freeze.json"),
        gpu_hours=0,
        files={p.name: f.checksum(p) for p in sorted(out.iterdir())},
        **ex.duration(begin),
    )
    (out / "run.json").write_text(json.dumps(log, indent=2) + "\n")
    print(len(changes) // 2, "continuations", len(points) // 2, "frames")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    main(cli.parse_args().output)
