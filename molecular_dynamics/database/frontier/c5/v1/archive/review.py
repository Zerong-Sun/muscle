"""Audit paired archived outcomes, without loading an engine or generating structures."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import platform
import re
import time
from collections import defaultdict
from datetime import datetime
from pathlib import Path

import numpy as np

from molecular_dynamics.database.frontier.internal import assess

HERE = Path(__file__).resolve().parent
OUT = HERE / "results/2026-12-29/C5-archive-001"
FRONT = HERE.parents[2]
MD = FRONT.parents[1]
GEN = FRONT / "generation/results"
INT = FRONT / "internal/results"
GPU = MD / "gpu/results/v1"
DOMAINS = ("1e8rA00", "1gcyA02", "1ha8A00", "1kloA01", "1kwgA03")
UNITS = ("pp", "pp", "nm", "nm")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def expected_inputs():
    files = [
        INT / "conformations.npz",
        INT / "runs.json.gz",
        INT / "scores.csv",
        INT / "costs.csv",
        INT / "controls.csv",
        INT.parent / "correct.py",
        INT.parent / "system_md.py",
        INT.parent / "assess.py",
        INT.parent / "baseline.py",
        GEN / "conformations.npz",
        GEN / "measurements.json",
        GEN / "states.csv",
        GEN / "prepare.csv",
        GEN / "scores.csv",
        GEN.parent / "produce.py",
        MD / "gpu/src/run.py",
        MD / "data/v1/topol.top",
        *(GPU / f"ns_stock_{seed}.log" for seed in (101, 202)),
    ]
    return {str(f.relative_to(MD)): digest(f) for f in files}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def encode(rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().encode()


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def metric_values(initial, xyz, weights, refs):
    """Compute the same losses as the original reports, with optional single held-out run."""
    # Only training-free geometry and summary routines are imported. No frame is an IID draw.
    if len(refs) == 1:
        a = initial - initial.mean(axis=0)
        i, j = np.triu_indices(len(a), 4)
        d = np.linalg.norm(a[i] - a[j], axis=1)
        masks = {"native": d < 0.8, "near_new": (d >= 0.8) & (d < 0.95)}

        def obs(x):
            geom = assess._geometry(x, a, i, j)
            return assess._observables(geom, np.full(len(x), 1 / len(x)))

        result = assess._compare(obs(xyz), obs(refs[0]), masks)
    else:
        result = assess.evaluate(initial, xyz, weights, refs)[0]
    return np.array([result[key] for key in assess.PRIMARY])


def contrasts(system, cohort, repeat, contrast, control, variant, left_ps, right_ps, ref_ps):
    for k, unit, a, b in zip(assess.PRIMARY, UNITS, control, variant, strict=True):
        factor = 100 if unit == "pp" else 1
        yield dict(
            system=system,
            contrast=contrast,
            repeat=repeat,
            metric=k,
            unit=unit,
            control=a * factor,
            variant=b * factor,
            delta=(b - a) * factor,
            cohort=cohort,
            control_ps=left_ps,
            variant_ps=right_ps,
            reference_ps=ref_ps,
        )


def window(system, initial, refs):
    """Each candidate gets another seed's full run as a common assessment target."""
    seeds, count, length = (
        ((101, 202), 20, 1000.0) if system == "villin" else ((21901, 21902), 50, 10.0)
    )
    require(refs.shape == (2, count, len(initial), 3), "incomplete paired reference")
    require(not np.array_equal(refs[0], refs[1]), "duplicated reference")
    cohort = "villin_reference" if system == "villin" else "five_reference"
    for j, seed in enumerate(seeds):
        target = refs[1 - j]
        half, full = [
            metric_values(initial, refs[j, :n], None, [target]) for n in (count // 2, count)
        ]
        repeat = f"{seed}_vs_{seeds[1 - j]}"
        yield from contrasts(
            system, cohort, repeat, "half_minus_full", full, half, length, length / 2, length
        )


def schedule(log, states, seeds):
    """Require matching per-replica clocks, not merely equal aggregate costs."""
    seed = log["seed"]
    v = [seed * 10 + j for j in range(1, 5)]
    if "per_state" in log:
        require(
            log["per_state"] == [200] * 4
            and log["pilot_steps"] == 40
            and log["steps"] == 800
            and len(log["temperature_K"]) == 20,
            "adaptive clock",
        )
        return 200, [72, 104, 136, 168, 200], v, "source_rule"
    require((log["k"], log["steps_per_start"], log["steps"]) == (4, 1000, 4000), "wrong budget")
    require(
        [(int(r["i"]), int(r["velocity_seed"])) for r in seeds] == list(enumerate(v)),
        "wrong velocity seed",
    )
    times = [600, 700, 800, 900, 1000]
    require(
        [(int(r["i"]), int(r["step"])) for r in states]
        == [(i, t) for i in range(4) for t in times],
        "frame clock mismatch",
    )
    require(
        all(np.isclose(float(r["ps"]), int(r["step"]) * 0.002) for r in states),
        "physical clock mismatch",
    )
    return 1000, times, v, "logged"


def pair(system, arm_pair, seed, logs, z, refs, initial, scores, costs, states, prep):
    gen = arm_pair[0] == "replica"
    cohort = (
        "villin_generation"
        if gen
        else ("villin_internal" if system == "villin" else "five_internal")
    )
    keys = [f"{arm}_{seed}" if gen else f"{system}/{arm}" for arm in arm_pair]
    left, right = [logs[key] for key in keys]
    require(
        left["seed"] == right["seed"] == seed and left["props"] == right["props"],
        "incompatible devices or seeds",
    )
    if gen:
        require(left["openmm"] == right["openmm"] == "8.6.1", "engine mismatch")
    clock = [
        schedule(log, states[key], prep[key]) for log, key in zip((left, right), keys, strict=True)
    ]
    require(clock[0] == clock[1], "unequal observation windows")
    n, frames, velocity, evidence = clock[0]
    historical = []
    errors = []
    for key in keys:
        prefix = key.replace("/", "_")
        np.testing.assert_array_equal(z[prefix + "_x0"], initial)
        xyz, w = z[prefix + "_xyz"], z[prefix + "_weights"]
        require(len(w) == len(xyz) == 20 and np.isfinite(xyz).all(), "incomplete ensemble")
        np.testing.assert_allclose(
            w, np.repeat(z[prefix + "_start_weights"] / 5, 5), rtol=0, atol=1e-12
        )
        numeric = metric_values(initial, xyz, w, refs)
        np.testing.assert_allclose(
            numeric, [float(scores[key][k]) for k in assess.PRIMARY], rtol=0, atol=1e-11
        )
        errors.append(numeric)
        historical.append(float(logs[key]["wall_s"] if gen else costs[key]["cold_s"]))
        if key == keys[0]:
            np.testing.assert_allclose(w, 1 / 20, atol=1e-12)
        else:
            equal = metric_values(initial, xyz, np.full(20, 1 / 20), refs)
    dt = n * 0.002
    ref = 1000 if system == "villin" else 10
    values = []
    for contrast, a, b in (
        ("archived", errors[0], errors[1]),
        ("equal_weights", errors[0], equal),
        ("weight_only", equal, errors[1]),
    ):
        values.extend(contrasts(system, cohort, seed, contrast, a, b, dt, dt, ref))
    design = dict(
        system=system,
        cohort=cohort,
        repeat=seed,
        control_id=keys[0],
        variant_id=keys[1],
        source="generation" if gen else "internal",
        forcefield="amber99sb" if system == "villin" else "ff14SB",
        solvent="TIP3P" if system == "villin" else "OBC2",
        integrator="Verlet" if system == "villin" else "LangevinMiddle",
        initial_temperature_K=300 if system == "villin" else 320,
        dt_ps=0.002,
        replicas=4,
        steps_per_replica=n,
        total_steps=4 * n,
        observation_ps=dt,
        saved_steps="|".join(map(str, frames)),
        velocity_seeds="|".join(map(str, velocity)),
        velocity_source=evidence,
        velocity_vectors_verified=False,
        control_cold_s=historical[0],
        variant_cold_s=historical[1],
        reference_ps=ref,
    )
    return values, design


def summary(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[(r["cohort"], r["system"], r["contrast"], r["metric"], r["unit"])].append(r)
    for (cohort, system, contrast, metric, unit), subset in sorted(groups.items()):
        a, b, d = [np.array([r[key] for r in subset]) for key in ("control", "variant", "delta")]
        yield dict(
            cohort=cohort,
            system=system,
            contrast=contrast,
            metric=metric,
            unit=unit,
            repeats=len(d),
            control=a.mean(),
            variant=b.mean(),
            delta=d.mean(),
            min_delta=d.min(),
            max_delta=d.max(),
            improved=int((d < -1e-12).sum()),
        )


def cohorts(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[(r["cohort"], r["contrast"], r["metric"], r["unit"])].append(r)
    for (cohort, contrast, metric, unit), subset in sorted(groups.items()):
        a, b, d = [np.array([r[key] for r in subset]) for key in ("control", "variant", "delta")]
        yield dict(
            cohort=cohort,
            contrast=contrast,
            metric=metric,
            unit=unit,
            systems=len(d),
            control=a.mean(),
            variant=b.mean(),
            delta=d.mean(),
            min_system_delta=d.min(),
            max_system_delta=d.max(),
            systems_improved=int((d < -1e-12).sum()),
        )


def analyze():
    schedules, pairs, controls = [], [], []
    gen = json.loads((GEN / "measurements.json").read_text())
    logs = json.loads(gzip.decompress((INT / "runs.json.gz").read_bytes()))
    costs = {r["domain"] + "/" + r["op"]: r for r in read(INT / "costs.csv")}
    scores = {
        r["domain"] + "/" + r["op"]: r
        for r in read(INT / "scores.csv")
        if r["stage"] == "xyz" and r["target"] == "local"
    }
    scores.update({r["run"]: r for r in read(GEN / "scores.csv") if r["stage"] == "xyz"})
    states, prep = defaultdict(list), defaultdict(list)
    for filename, groups in (("states.csv", states), ("prepare.csv", prep)):
        for r in read(GEN / filename):
            groups[r["run"]].append(r)
    require(
        "seed*10+i+1" in (INT.parent / "correct.py").read_text(),
        "unrecognized internal velocity rule",
    )
    for name in DOMAINS:
        for i in (1, 2):
            ref = logs[f"{name}/ref{i}"]
            require(
                ref["seed"] == 21900 + i and ref["steps"] == 5000 and len(ref["potential"]) == 50,
                "reference clock mismatch",
            )
    for r in read(INT / "controls.csv"):
        controls.append(
            dict(
                system=r["domain"],
                role=r["op"],
                seed=r["seed"],
                steps=r["steps"],
                historical_wall_s=r["process_s"],
            )
        )
    for seed in (101, 202):
        text = (GPU / f"ns_stock_{seed}.log").read_text()
        wall = re.search(r"(?m)^\s*([\d.]+)\s+real\b", text).group(1)
        controls.append(
            dict(system="villin", role="stock", seed=seed, steps=500000, historical_wall_s=wall)
        )
    with np.load(INT / "conformations.npz") as iz, np.load(GEN / "conformations.npz") as gz:
        for system in ("villin", *DOMAINS):
            initial = iz[system + "_initial"]
            refs = iz[system + "_refs"]
            pairs.extend(window(system, initial, refs))
            jobs = [
                (("plain", "fixed"), 22001, logs, iz),
                (("plain_b", "fixed_b"), 22002, logs, iz),
            ]
            if system == "villin":
                jobs.extend((("replica", "four"), seed, gen, gz) for seed in (19001, 19002, 19003))
            for arms, seed, info, data in jobs:
                vals, meta = pair(
                    system, arms, seed, info, data, refs, initial, scores, costs, states, prep
                )
                schedules.append(meta)
                pairs.extend(vals)
    aggregate = list(summary(pairs))
    return {
        "paired": pairs,
        "runs": schedules,
        "controls": controls,
        "summary": aggregate,
        "cohorts": list(cohorts(aggregate)),
    }


def execute(out=None):
    wall, cpu = time.perf_counter(), time.process_time()
    inputs = expected_inputs()
    tables = {k + ".csv": encode(v) for k, v in analyze().items()}
    meta = dict(
        source_sha256=inputs,
        script_sha256=digest(Path(__file__)),
        results_sha256={k: hashlib.sha256(v).hexdigest() for k, v in tables.items()},
        run=OUT.name,
        table_bytes=sum(map(len, tables.values())),
    )
    if out is None:
        saved = json.loads((OUT / "meta.json").read_text())
        require(all(saved[k] == v for k, v in meta.items()), "archive provenance mismatch")
        require(all((OUT / k).read_bytes() == v for k, v in tables.items()), "modified results")
    else:
        out.mkdir(parents=True, exist_ok=False)
        for key, value in tables.items():
            (out / key).write_bytes(value)
        meta.update(
            completed=datetime.now().astimezone().isoformat(),
            python=platform.python_version(),
            numpy=np.__version__,
            wall_s=time.perf_counter() - wall,
            cpu_s=time.process_time() - cpu,
            gpu_s=0,
            fee=None,
        )
        (out / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(OUT.name, "validated", ", ".join(tables))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Write a fresh audit. Otherwise verify.")
    execute(parser.parse_args().out)
