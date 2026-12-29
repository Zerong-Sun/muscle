"""Score only sealed replay outputs. Keep numerical failures separate from geometry warnings."""

import argparse
import csv
import json
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ....internal import assess
from .simulate import ARCHIVE, COUNT, DOMAINS, HERE, OLD, ROOT, frozen, inputs, sha, v1

ID = "2026-12-29-D1-002"
RERUN = HERE.parent / "runs" / ID
REF = v1.INTERNAL / "results/conformations.npz"
SEED = 173901
DRAWS = 10000
METRICS = (*assess.PRIMARY, "invalid_fraction")
ARMS = ("G0", "G1", "G2", "G5-raw", "G2-correlated")
PAIRS = (("G2-correlated", "G2"), ("G2", "G5-raw"), ("G2", "G1"), ("G1", "G0"))
CLOCKS = ("wall_s", "cpu_s")


def load_table(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def check_sources(base):
    files = [
        Path(__file__),
        HERE / "protocol.md",
        Path(assess.__file__),
        OLD / "freeze.json",
        RERUN / "freeze.json",
    ]
    sources = {}
    for label, folder, run in [
        ("cached", ARCHIVE, OLD),
        ("raw", base / "raw", OLD),
        ("correlated", base / "correlated", RERUN),
    ]:
        m = folder / "manifest.json"
        meta = json.loads(m.read_text())
        sources[label] = sha(m)
        for name, expected in meta["files"].items():
            if sha(folder / name) != expected:
                raise ValueError(f"Changed replay: {name}")
        if meta["frozen_predictions_sha256"] != frozen(run)[1]:
            raise ValueError("Wrong frozen coordinate source")
        if label != "cached" and (meta["source_sha256"] != inputs() or meta["workers"] > 4):
            raise ValueError("Unexpected replay source or concurrency")
        if meta["device"] != "CPU" or meta["threads_per_context"] != 1 or meta["openmm"] != "8.3.1":
            raise ValueError("Replay protocol mismatch")
    old = json.loads((OLD / "freeze.json").read_text())
    new = json.loads((RERUN / "freeze.json").read_text())
    if not (
        sha(OLD / "split.json")
        == old["files"]["split.json"]
        == sha(RERUN / "split.json")
        == new["files"]["split.json"]
        and new["v1_sha256"] == sha(OLD / "freeze.json")
        and new["rho"] == 0.5
    ):
        raise ValueError("Changed ancestry, correlation or split")
    if sha(REF) != old["code_and_inputs"][str(REF.relative_to(ROOT))]:
        raise ValueError("Changed references")
    return {**sources, **{str(p.relative_to(ROOT)): sha(p) for p in files}, "references": sha(REF)}


def observe(initial, refs, frames):
    """No partial ensemble scoring. A finite but distorted sample remains in the diagnostic."""
    if len(frames) != COUNT or not np.isfinite(frames).all():
        return np.full((2, 4), np.nan), None
    _, _, _, masks, geom, obs = assess._setup(initial, frames, refs)
    pred = assess._observables(geom, np.full(COUNT, 1 / COUNT))
    values = np.array(
        [[r[k] for k in assess.PRIMARY] for r in (assess._compare(pred, q, masks) for q in obs)]
    )
    scores, _, _ = assess.evaluate(initial, frames, np.ones(COUNT), refs)
    np.testing.assert_allclose(values.mean(0), [scores[k] for k in assess.PRIMARY], atol=1.0e-12)
    return values, scores["pass_all"]


def validate_frame(row, seed, x, ca, pred):
    if (int(row["integrator_seed"]), int(row["velocity_seed"]), int(row["model_seed"])) != (
        seed,
        seed + 100000,
        17,
    ):
        raise ValueError("Unpaired random seeds")
    if row["status"] == "failed":
        if not np.isnan(x).all() or not row.get("error"):
            raise ValueError("Unrecorded failure")
        return "failure"
    if row["status"] != "ok" or not np.isfinite(x).all():
        raise ValueError("Invalid numeric result")
    stage = row["stage"]
    xyz = x if stage == "ca" else x[ca]
    stats = v1.ca_stats(xyz, pred)
    if stage in ("ca", "placed") and stats["ca_rmsd_to_pred_nm"] > 1.0e-6:
        raise ValueError("C-alpha reconstruction changed predictions")
    if int(row["ca_valid"]) != stats["ca_valid"]:
        raise ValueError("C-alpha geometry flag mismatch")
    alert = False
    if stage != "ca":
        alert = (
            float(row["heavy_bond_max_abs_nm"]) > 0.05
            or float(row["nonbonded_heavy_min_nm"]) < 0.18
        )
        if int(row["geometry_alert"]) != int(alert) or not np.isfinite(
            float(row["potential_kj_mol"])
        ):
            raise ValueError("Heavy-atom diagnostic mismatch")
    return "valid" if stats["ca_valid"] and not alert else "warning"


def collect(base):
    values, domains, frames = {}, [], []
    old_scores = {
        (x["domain"], x["group"], x["stage"]): x for x in load_table(ARCHIVE / "scores.csv")
    }
    for label in ARMS:
        cached = label in v1.GROUPS
        corr = label == "G2-correlated"
        group = "G2" if corr else label
        folder = ARCHIVE if cached else base / ("correlated" if corr else "raw")
        run = RERUN if corr else OLD
        logs = load_table(folder / "stages.csv")
        with (
            np.load(folder / "all_atom.npz") as archive,
            np.load(frozen(run)[0]) as pred,
            np.load(REF) as data,
        ):
            for n, d in enumerate(DOMAINS):
                ca = archive[d + "__indices"]
                np.testing.assert_array_equal(ca, data[d + "_ca"])
                initial, refs = data[d + "_initial"], data[d + "_refs"]
                predictions = pred[f"{d}__{group}__17"][:COUNT].astype(float)
                (prep,) = [r for r in logs if r["domain"] == d and r["stage"] == "prepare"]
                track = [r for r in logs if r["domain"] == d and r["group"] == group]
                overhead = {k: float(prep[k]) / (len(v1.GROUPS) if cached else 1) for k in CLOCKS}
                for stage in v1.STAGES:
                    key = (d, label, stage)
                    rows = sorted(
                        [r for r in track if r["stage"] == stage], key=lambda r: int(r["frame"])
                    )
                    if [int(r["frame"]) for r in rows] != list(range(COUNT)):
                        raise ValueError(f"Missing or duplicate stage logs: {key}")
                    x = archive[f"{d}__{group}__{stage}"]
                    status = []
                    for i, row in enumerate(rows):
                        state = validate_frame(row, 70001 + n * 100 + i, x[i], ca, predictions[i])
                        status.append(state)
                        frames.append(
                            dict(
                                domain=d,
                                arm=label,
                                stage=stage,
                                frame=i,
                                state=state,
                                energy_kj_mol=row.get("potential_kj_mol", ""),
                                max_bond_error_nm=row.get("heavy_bond_max_abs_nm", ""),
                                min_nonbonded_nm=row.get("nonbonded_heavy_min_nm", ""),
                                error=row.get("error", ""),
                            )
                        )
                    xyz = x if stage == "ca" else x[:, ca]
                    errors, passed = observe(initial, refs, xyz)
                    invalid = (COUNT - status.count("valid")) / COUNT
                    values[key] = np.column_stack([errors, np.full(2, invalid)])
                    result = dict(
                        domain=d,
                        arm=label,
                        stage=stage,
                        starts=COUNT,
                        valid=status.count("valid"),
                        warnings=status.count("warning"),
                        failed=status.count("failure"),
                        pass_all=passed,
                        complete=int(passed is not None),
                    )
                    for k in CLOCKS:
                        result["prepare_share_" + k] = overhead[k] if stage == "ca" else 0.0
                        result["setup_" + k] = (
                            sum(float(r[k]) for r in track if r["stage"] == "setup")
                            if stage == "ca"
                            else 0.0
                        )
                        result[k] = sum(float(r[k]) for r in rows)
                    if cached and (old_scores[d, group, stage]["status"] == "ok") != (
                        passed is not None
                    ):
                        raise ValueError("Changed v1 coverage")
                    if passed is not None:
                        for j, m in enumerate(assess.PRIMARY):
                            result[m] = errors[:, j].mean()
                            result["low_" + m] = errors[:, j].min()
                            result["high_" + m] = errors[:, j].max()
                            if cached:
                                np.testing.assert_allclose(
                                    result[m],
                                    float(old_scores[d, group, stage][m]),
                                    rtol=0,
                                    atol=1e-10,
                                )
                    domains.append(result)
    return values, domains, frames


@lru_cache(maxsize=32)
def weights(groups):
    """Bootstrap entire topology groups, domains and whole reference trajectories."""
    rng = np.random.default_rng(SEED)
    point = np.zeros((len(DOMAINS), 2))
    boot = np.zeros((DRAWS, len(DOMAINS), 2))
    sampled = rng.integers(len(groups), size=(DRAWS, len(groups)))
    for k, group in enumerate(groups):
        ids = [DOMAINS.index(d) for d in group]
        point[ids] = 1 / (len(groups) * len(ids) * 2)
        a, _ = np.where(sampled == k)
        a = np.repeat(a, len(group))
        domains = rng.choice(ids, len(a))
        runs = rng.integers(2, size=(len(a), 2))
        np.add.at(boot, (a[:, None], domains[:, None], runs), 1 / (len(groups) * len(ids) * 2))
    return point.ravel(), boot.reshape(DRAWS, -1)


def statistics(values, folds):
    output = []
    for candidate, baseline in [*((g, None) for g in ARMS), *PAIRS]:
        for stage in v1.STAGES:
            block = np.stack([values[d, candidate, stage] for d in DOMAINS])
            if baseline:
                block -= np.stack([values[d, baseline, stage] for d in DOMAINS])
            common = {d for d, x in zip(DOMAINS, block, strict=True) if np.isfinite(x).all()}
            # A finite trajectory can still have impossible geometry. Keep the numerical
            # diagnostic, but explicitly count paired domains that have no alerts.
            clean = {
                d
                for d in common
                if values[d, candidate, stage][0, -1] == 0
                and (not baseline or values[d, baseline, stage][0, -1] == 0)
            }
            for scope in (
                ["all", "complete_only"] if common and len(common) < len(DOMAINS) else ["all"]
            ):
                chosen = set(DOMAINS) if scope == "all" else common
                groups = tuple(
                    tuple(d for d in group if d in chosen) for group in folds if set(group) & chosen
                )
                w, b = weights(groups)
                flat = np.nan_to_num(block.reshape(-1, len(METRICS)))
                avg = w @ flat
                lo, hi = np.quantile(b @ flat, [0.025, 0.975], axis=0)
                for k, name in enumerate(METRICS):
                    if scope != "all" and name == "invalid_fraction":
                        continue
                    available = name == "invalid_fraction" or chosen == common
                    interval = available and len(groups) >= 2
                    output.append(
                        dict(
                            candidate=candidate,
                            baseline=baseline or "",
                            stage=stage,
                            scope=scope,
                            domains="|".join(sorted(chosen)),
                            topology_count=len(groups),
                            all_valid_domains=len(clean),
                            metric=name,
                            mean=avg[k] if available else None,
                            lo95=lo[k] if interval else None,
                            hi95=hi[k] if interval else None,
                        )
                    )
    return output


def costs(domains):
    for label in ARMS:
        running = dict.fromkeys(CLOCKS, 0.0)
        for stage in v1.STAGES:
            rows = [r for r in domains if r["arm"] == label and r["stage"] == stage]
            counts = {
                k: sum(r[k] for r in rows)
                for k in ("starts", "valid", "failed", "warnings", "complete")
            }
            times = {}
            for k in CLOCKS:
                amount = sum(r[k] + r["prepare_share_" + k] + r["setup_" + k] for r in rows)
                running[k] += amount
                times["stage_" + k] = amount
                times["cumulative_" + k] = running[k]
                times["per_valid_" + k] = running[k] / counts["valid"] if counts["valid"] else None
            yield dict(
                arm=label,
                stage=stage,
                cached=int(label in v1.GROUPS),
                **counts,
                all_valid_domains=sum(r["valid"] == COUNT for r in rows),
                passes=sum(r["pass_all"] or 0 for r in rows),
                **times,
            )


def pairs(frames):
    index = {(r["arm"], r["domain"], r["frame"], r["stage"]): r for r in frames}
    for candidate, baseline in PAIRS:
        for d in DOMAINS:
            for i in range(COUNT):
                row = dict(candidate=candidate, baseline=baseline, domain=d, frame=i)
                for side, arm in (("candidate", candidate), ("baseline", baseline)):
                    for s in ("minimized", "md"):
                        row[side + "_" + s] = index[arm, d, i, s]["state"]
                row["valid_change"] = int(row["candidate_md"] == "valid") - int(
                    row["baseline_md"] == "valid"
                )
                yield row


def report(base, out):
    sources = check_sources(base)
    values, domains, frames = collect(base)
    folds = [v["test"] for v in json.loads((OLD / "split.json").read_text()).values()]
    stat = statistics(values, folds)
    out.mkdir(parents=True, exist_ok=False)
    for name, rows in (
        ("domains", domains),
        ("frames", frames),
        ("costs", list(costs(domains))),
        ("paired_starts", list(pairs(frames))),
        ("intervals", stat),
    ):
        v1.table(out / (name + ".csv"), rows)
    return sources


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["score", "verify"])
    parser.add_argument("base", type=Path, nargs="?", default=HERE / ID)
    args = parser.parse_args()
    tic = v1.clock()
    out = args.base / "results"
    if args.action == "score":
        sources = report(args.base, out)
        hashes = {r.name: sha(r) for r in out.glob("*.csv")}
        meta = dict(
            sources=sources,
            files=hashes,
            draws=DRAWS,
            seed=SEED,
            numpy=np.__version__,
            **v1.elapsed(tic),
        )
        (out / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
    else:
        archive = json.loads((out / "manifest.json").read_text())
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "results"
            sources = report(args.base, path)
            if sources != archive["sources"] or set(archive["files"]) != {
                r.name for r in path.glob("*.csv")
            }:
                raise ValueError("Source or output list mismatch")
            for name, expected in archive["files"].items():
                if sha(out / name) != expected or sha(path / name) != expected:
                    raise ValueError(f"Changed physical assessment: {name}")
        print(
            "Verified 100 starts, 400 frames, 100 ensemble records and paired intervals.",
            v1.elapsed(tic),
        )


if __name__ == "__main__":
    main()
