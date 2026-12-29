"""D1 post-freeze replay. All positions in nm, all dynamics on one CPU thread."""

import argparse
import csv
import json
import platform
from datetime import datetime
from hashlib import sha256
from pathlib import Path
from time import perf_counter, process_time

import numpy as np

HERE = Path(__file__).resolve().parent
INTERNAL = HERE.parents[2] / "internal"
DATA = INTERNAL / "data"
DOMAINS = ("1ha8A00", "1e8rA00", "1kloA01", "1kwgA03", "1gcyA02")
GROUPS = ("G0", "G1", "G2")
STAGES = ("ca", "placed", "minimized", "md")
COUNT = 4


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def clock():
    return np.array([perf_counter(), process_time()])


def elapsed(start):
    t, c = clock() - start
    return dict(wall_s=float(t), cpu_s=float(c))


def table(path, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def align(x, target):
    """Fit x to target with positive determinant, never reflect stereocenters."""
    u, _, vh = np.linalg.svd((x - x.mean(0)).T @ (target - target.mean(0)))
    u[:, -1] *= np.sign(np.linalg.det(u @ vh))
    return (x - x.mean(0)) @ (u @ vh) + target.mean(0)


def prepare(domain):
    import openmm as mm
    from openmm import app, unit

    from molecular_dynamics.database.frontier.internal.system_md import load_domain

    top, xyz = load_domain(DATA, domain)
    ca = np.array([a.index for a in top.atoms() if a.name == "CA"])
    assignment = np.clip([a.residue.index - 1 for a in top.atoms()], 0, len(ca) - 1)
    np.testing.assert_array_equal(assignment[ca], np.arange(len(ca)))
    ff = app.ForceField("amber14/protein.ff14SB.xml", "implicit/obc2.xml")
    system = ff.createSystem(
        top, nonbondedMethod=app.NoCutoff, constraints=app.HBonds, removeCMMotion=True
    )
    heavy = np.array([a.element.atomic_number > 1 for a in top.atoms()])
    check = np.triu(heavy[:, None] & heavy, k=1)
    (force,) = (f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    for n in range(force.getNumExceptions()):
        i, j = force.getExceptionParameters(n)[:2]
        check[min(i, j), max(i, j)] = False
    (bond,) = (f for f in system.getForces() if isinstance(f, mm.HarmonicBondForce))
    i, j, ideal = zip(
        *[bond.getBondParameters(n)[:3] for n in range(bond.getNumBonds())], strict=True
    )
    bonds = (np.array(i), np.array(j), np.array([v.value_in_unit(unit.nanometer) for v in ideal]))
    if not (heavy[bonds[0]] & heavy[bonds[1]]).all():
        raise ValueError("Unexpected force field bond list")
    return xyz, ca, assignment, system, bonds, np.where(check)


def ca_stats(x, pred):
    i, j = np.triu_indices(len(x), 1)
    closest = np.linalg.norm(x[i] - x[j], axis=1).min()
    longest = np.linalg.norm(np.diff(x, axis=0), axis=1).max()
    shift = np.sqrt(np.sum((align(x, pred) - pred) ** 2, axis=1).mean())
    return dict(
        ca_min_nm=closest,
        ca_max_step_nm=longest,
        ca_rmsd_to_pred_nm=shift,
        ca_valid=int(closest >= 0.25 and longest <= 0.45),
    )


def one(inputs, prediction, seed, output, tag, rows):
    import openmm as mm
    from openmm import unit

    template, ca, assignment, system, bonds, nonbonded = inputs
    key = tag["domain"] + "__" + tag["group"]
    t = clock()
    integrator = mm.LangevinMiddleIntegrator(320.0, 1.0, 0.002)
    integrator.setRandomNumberSeed(seed)
    integrator.setConstraintTolerance(1.0e-6)
    ctx = mm.Context(
        system,
        integrator,
        mm.Platform.getPlatformByName("CPU"),
        {"Threads": "1", "DeterministicForces": "true"},
    )
    rows.append(dict(**tag, stage="setup", status="ok", **elapsed(t)))
    base = template[ca]
    for stage in STAGES:
        row = dict(**tag, stage=stage, status="ok")
        t = clock()
        try:
            if stage == "ca":
                x = align(prediction, base)
                row.update(ca_stats(x, prediction))
            else:
                if stage == "placed":
                    ctx.setPositions(template + (x - base)[assignment])
                elif stage == "minimized":
                    ctx.applyConstraints(1.0e-6)
                    mm.LocalEnergyMinimizer.minimize(ctx, 50.0, 30)
                    ctx.applyConstraints(1.0e-6)
                else:
                    ctx.setVelocitiesToTemperature(320.0, seed + 100000)
                    integrator.step(50)
                state = ctx.getState(getPositions=True, getEnergy=True)
                x = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
                energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
                if not np.isfinite(energy) or not np.isfinite(x).all():
                    raise ValueError("Nonfinite energy or positions")
                if stage == "placed":
                    np.testing.assert_allclose(x[ca], align(prediction, base), rtol=0, atol=1.0e-6)
                i, j, ideal = bonds
                errors = np.abs(np.linalg.norm(x[i] - x[j], axis=1) - ideal)
                a, b = nonbonded
                closest = np.linalg.norm(x[a] - x[b], axis=1).min()
                row.update(
                    ca_stats(x[ca], prediction),
                    potential_kj_mol=energy,
                    heavy_bond_max_abs_nm=errors.max(),
                    heavy_bond_mae_nm=errors.mean(),
                    nonbonded_heavy_min_nm=closest,
                    geometry_alert=int(closest < 0.18 or errors.max() > 0.05),
                )
            output[key + "__" + stage][tag["frame"]] = x
        except Exception as err:
            row.update(status="failed", error=f"{type(err).__name__}: {err}")
        row.update(elapsed(t))
        rows.append(row)
        if row["status"] == "failed":
            break


def template_test():
    """No predictions, references or result directories are accessed."""
    for n, domain in enumerate(DOMAINS):
        t = clock()
        inputs = prepare(domain)
        template, ca = inputs[:2]
        pred = template[ca] @ np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]]) + [1, -2, 3]
        arrays = {
            f"{domain}__A__{s}": np.empty((1, len(ca if s == "ca" else template), 3))
            for s in STAGES
        }
        rows = []
        one(inputs, pred, 1000 + n, arrays, dict(domain=domain, group="A", frame=0), rows)
        print(domain, elapsed(t), [(r["stage"], r["status"]) for r in rows], flush=True)
        if rows[-1]["status"] != "ok" or rows[-1]["stage"] != "md":
            raise ValueError(rows[-1])
        np.testing.assert_allclose(arrays[f"{domain}__A__placed"][0], template, atol=1.0e-6)


def frozen(run):
    expected = json.loads((run / "freeze.json").read_text())["files"]["predictions.npz"]
    path = run / "predictions.npz"
    actual = digest(path)
    if expected != actual:
        raise ValueError("D1 prediction checksum mismatch")
    return path, actual


def replay_domain(args):
    n, domain, seqs = args
    t = clock()
    inputs = prepare(domain)
    template, ca = inputs[:2]
    rows = [dict(domain=domain, stage="prepare", status="ok", **elapsed(t))]
    arrays = {domain + "__indices": ca}
    for g in GROUPS:
        if seqs[g].shape != (32, len(ca), 3) or not np.isfinite(seqs[g][:COUNT]).all():
            raise ValueError(f"Bad prediction array for {domain} {g}")
        for stage in STAGES:
            size = len(ca if stage == "ca" else template)
            arrays[f"{domain}__{g}__{stage}"] = np.full((COUNT, size, 3), np.nan)
    for i in range(COUNT):
        seed = 70001 + n * 100 + i
        for k in range(len(GROUPS)):
            g = GROUPS[(i + k + n) % len(GROUPS)]
            tag = dict(
                domain=domain,
                group=g,
                model_seed=17,
                frame=i,
                integrator_seed=seed,
                velocity_seed=seed + 100000,
            )
            t = clock()
            try:
                one(inputs, seqs[g][i].astype(float), seed, arrays, tag, rows)
            except Exception as err:
                rows.append(
                    dict(
                        **tag,
                        stage="setup",
                        status="failed",
                        error=f"{type(err).__name__}: {err}",
                        **elapsed(t),
                    )
                )
        print(domain, i + 1, "of", COUNT, flush=True)
    return rows, arrays


def score(run, out, frozen_sha, atom_sha):
    # Access references only after *both* prediction archives have been written and checked.
    from molecular_dynamics.database.frontier.internal.assess import PRIMARY, evaluate

    if frozen(run)[1] != frozen_sha or digest(out / "all_atom.npz") != atom_sha:
        raise ValueError("Prediction changed after replay")
    refs = INTERNAL / "results" / "conformations.npz"
    scores = []
    with np.load(refs) as z, np.load(out / "all_atom.npz") as pred:
        for d in DOMAINS:
            ca = pred[d + "__indices"]
            np.testing.assert_array_equal(z[d + "_ca"], ca)
            initial = z[d + "_initial"]
            reference = z[d + "_refs"]
            if reference.shape != (2, 50, len(ca), 3):
                raise ValueError(f"Unexpected local references: {d}")
            for g in GROUPS:
                for s in STAGES:
                    x = pred[f"{d}__{g}__{s}"]
                    if s != "ca":
                        x = x[:, ca]
                    n = int(np.isfinite(x).all(axis=(1, 2)).sum())
                    row = dict(
                        domain=d,
                        group=g,
                        stage=s,
                        model_seed=17,
                        frames=n,
                        status="ok" if n == COUNT else "incomplete",
                    )
                    if n == COUNT:
                        summary, _, _ = evaluate(initial, x, np.ones(COUNT), reference)
                        for key in PRIMARY:
                            row[key] = summary[key]
                            row["ref_" + key] = summary["ref_" + key]
                        row["pass_all"] = summary["pass_all"]
                    scores.append(row)
    return scores, digest(refs)


def replay(run, out, workers):
    from concurrent.futures import ProcessPoolExecutor
    from multiprocessing import get_context
    from resource import RUSAGE_CHILDREN, getrusage

    import openmm as mm

    start = clock()
    before = getrusage(RUSAGE_CHILDREN)
    started = datetime.now().astimezone().isoformat()
    path, checksum = frozen(run)
    with np.load(path) as data:
        jobs = [(n, d, {g: data[f"{d}__{g}__17"] for g in GROUPS}) for n, d in enumerate(DOMAINS)]
    out.mkdir(parents=True, exist_ok=False)
    arrays, rows = {}, []
    with ProcessPoolExecutor(workers, mp_context=get_context("spawn")) as pool:
        for stats, coords in pool.map(replay_domain, jobs):
            rows.extend(stats)
            arrays.update(coords)
    after = getrusage(RUSAGE_CHILDREN)
    table(out / "stages.csv", rows)
    np.savez_compressed(out / "all_atom.npz", **arrays)
    atom_sha = digest(out / "all_atom.npz")
    scoring_start = clock()
    scores, reference_sha = score(run, out, checksum, atom_sha)
    table(out / "scores.csv", scores)
    manifest = dict(
        started=started,
        run=run.name,
        openmm=mm.__version__,
        numpy=np.__version__,
        python=platform.python_version(),
        platform=platform.platform(),
        workers=workers,
        threads_per_context=1,
        device="CPU",
        coordinates="nm",
        frozen_predictions_sha256=checksum,
        reference_archive_sha256=reference_sha,
        input_sha256={
            p.name: digest(p)
            for p in [
                Path(__file__),
                INTERNAL / "system_md.py",
                INTERNAL / "assess.py",
                *(DATA / f"{d}.{ext}" for d in DOMAINS for ext in ("pdb", "bonds")),
            ]
        },
        files={name: digest(out / name) for name in ("stages.csv", "all_atom.npz", "scores.csv")},
        failures=sum(r["status"] == "failed" for r in rows),
        md_completed=sum(r["status"] == "ok" and r["stage"] == "md" for r in rows),
        worker_stage_cpu_s=sum(r["cpu_s"] for r in rows),
        all_workers_cpu_s=(after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime),
        scoring=elapsed(scoring_start),
        parent=elapsed(start),
    )
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    if manifest["md_completed"] != len(DOMAINS) * len(GROUPS) * COUNT:
        raise RuntimeError("Incomplete replay. See stages.csv.")


def verify(run, out):
    """Recheck coordinates, coverage and scores using NumPy without OpenMM."""
    meta = json.loads((out / "manifest.json").read_text())
    for name, sha in meta["input_sha256"].items():
        if name == "replay.py":
            source = out / name if (out / name).exists() else Path(__file__)
        elif name.endswith(".py"):
            source = INTERNAL / name
        else:
            source = DATA / name
        if digest(source) != sha:
            raise ValueError(f"Changed replay input: {name}")
    for name, sha in meta["files"].items():
        if digest(out / name) != sha:
            raise ValueError(f"Changed replay archive: {name}")
    path, checksum = frozen(run)
    if checksum != meta["frozen_predictions_sha256"]:
        raise ValueError("Mismatched D1 run")
    with (out / "stages.csv").open(newline="") as f:
        logs = list(csv.DictReader(f))
    errors = {
        (r["domain"], r["group"], int(r["frame"])): r["stage"]
        for r in logs
        if r["status"] == "failed"
    }
    if len(errors) != meta["failures"] or meta["md_completed"] + len(errors) != COUNT * len(
        DOMAINS
    ) * len(GROUPS):
        raise ValueError("Failed-run count mismatch")
    with np.load(path) as source, np.load(out / "all_atom.npz") as stored:
        for d in DOMAINS:
            indices = stored[d + "__indices"]
            for g in GROUPS:
                prefix = f"{d}__{g}__"
                pred = source[prefix + "17"][:COUNT]
                ca = stored[prefix + "ca"]
                for x, y in zip(pred, ca, strict=True):
                    np.testing.assert_allclose(align(x.astype(float), y), y, rtol=0, atol=1e-8)
                placed = stored[prefix + "placed"][:, indices]
                np.testing.assert_allclose(placed, ca, rtol=0, atol=1e-6)
                for s in STAGES:
                    for i, coords in enumerate(stored[prefix + s]):
                        error = errors.get((d, g, i))
                        missing = error and (
                            error == "setup" or STAGES.index(s) >= STAGES.index(error)
                        )
                        if not (np.isnan(coords).all() if missing else np.isfinite(coords).all()):
                            raise ValueError(f"Failed-run coordinates mismatch: {prefix}{s} {i}")
    scores, ref_hash = score(run, out, checksum, meta["files"]["all_atom.npz"])
    if ref_hash != meta["reference_archive_sha256"]:
        raise ValueError("Reference archive changed")
    with (out / "scores.csv").open(newline="") as f:
        for prior, current in zip(csv.DictReader(f), scores, strict=True):
            if any(prior[k] for k in prior.keys() - current.keys()):
                raise ValueError("Unexpected score for incomplete ensemble")
            for key, val in current.items():
                if isinstance(val, str):
                    if prior[key] != val:
                        raise ValueError(f"Changed score key: {key}")
                else:
                    np.testing.assert_allclose(float(prior[key]), val, rtol=0, atol=1e-10)
    print(
        len(scores),
        "sets verified, including",
        sum(x["status"] != "ok" for x in scores),
        "incomplete ensembles and",
        len(errors),
        "failed starts",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--smoke", action="store_true", help="Only static template checks")
    p.add_argument("--verify", action="store_true", help="Recompute scores without OpenMM")
    p.add_argument("--run", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--workers", type=int, choices=range(1, 6), default=5)
    a = p.parse_args()
    if a.smoke:
        template_test()
    elif a.run and a.out:
        if a.verify:
            verify(a.run, a.out)
        else:
            replay(a.run, a.out, a.workers)
    else:
        p.error("Supply --smoke or both --run and --out")


if __name__ == "__main__":
    main()
