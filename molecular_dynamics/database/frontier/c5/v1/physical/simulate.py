"""Generate and freeze the C5 development and paired observation panels."""

import argparse
import csv
import hashlib
import platform
import subprocess
import time
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

import numpy as np
import openmm as mm

from .common import (
    ARMS,
    CFG,
    DATA,
    END,
    HERE,
    PROTEIN,
    WATER,
    aligned_rmsd,
    ca_index,
    digest,
    dump,
    fingerprint,
    output_digest,
    seed,
    table,
)
from .physics import INC, Context, frozen, maxwell, model, templates


@contextmanager
def timed(out, phase, arm, block=-1, draw=-1, rng_seed=0, steps=0):
    t, c = time.perf_counter(), time.process_time()
    row = dict(
        phase=phase,
        arm=arm,
        block=block,
        draw=draw,
        seed=rng_seed,
        steps=steps,
        status="ok",
        exception="",
    )
    try:
        yield
    except Exception as exc:
        row.update(status="failed", exception=repr(exc))
        raise
    finally:
        row.update(wall_s=time.perf_counter() - t, cpu_s=time.process_time() - c)
        with (out / "costs.csv").open("a", newline="") as f:
            w = csv.DictWriter(f, list(row), lineterminator="\n")
            if not f.tell():
                w.writeheader()
            w.writerow(row)


def constraints(system):
    return [
        (int(i), int(j), float(d.value_in_unit(mm.unit.nanometer)))
        for i, j, d in (
            system.getConstraintParameters(k) for k in range(system.getNumConstraints())
        )
    ]


def build(out):
    with timed(out, "setup", "explicit"):
        s, top, x, box = templates()
        gpu = Context(s)
        initial = gpu.project(x)
        contexts = {"explicit": gpu}
        description = {}
    for group in ("water", "ion"):
        with timed(out, "setup", group):
            contexts[group] = Context(frozen(s, group))
    for arm in CFG["models"]:
        with timed(out, "setup", arm):
            imp = model(top, arm)
            contexts[arm] = Context(imp)
            description[arm] = {
                f.getName(): hashlib.sha256(mm.XmlSerializer.serialize(f).encode()).hexdigest()
                for f in imp.getForces()
            }
            if arm == "base":
                baseline = constraints(imp)
            elif constraints(imp) != baseline or not np.array_equal(
                contexts[arm].mass, contexts["base"].mass
            ):
                raise ValueError("implicit masses or constraints differ")
    summary = {k: dict(system_hash=v.system_hash, properties=v.info) for k, v in contexts.items()}
    ff = INC / "amber99sb.ff"
    gmx = {
        name: digest(ff / name)
        for name in ("forcefield.itp", "ffnonbonded.itp", "ffbonded.itp", "tip3p.itp", "ions.itp")
    }
    params = Path(mm.app.__file__).parent / "data"
    xml = {name: digest(params / name) for pair in CFG["models"].values() for name in pair}
    impl = contexts["base"].project(initial[:PROTEIN])
    if np.max(np.abs(impl - initial[:PROTEIN])) > 2e-6:
        raise ValueError("solute start mismatch")
    np.savez_compressed(
        out / "start.npz",
        explicit=initial,
        implicit=impl,
        box=box,
        mass=gpu.mass,
        implicit_mass=contexts["base"].mass,
    )
    dump(out / "models.json", dict(systems=summary, force_hashes=description, gromacs=gmx, xml=xml))
    return contexts, initial, impl


def main(out):
    t, c = time.perf_counter(), time.process_time()
    out.mkdir(parents=True, exist_ok=False)
    files = ("common.py", "physics.py", "simulate.py", "design.json", "PROTOCOL.md")
    versions = output_digest(HERE, files)
    git = subprocess.run(["git", "rev-parse", "HEAD"], cwd=HERE, capture_output=True, text=True)
    dump(
        out / "inputs.json",
        dict(
            started=datetime.now().astimezone().isoformat(),
            code=versions,
            git_base=git.stdout.strip(),
            system=platform.platform(),
            python=platform.python_version(),
            numpy=np.__version__,
            openmm=mm.__version__,
            input_checksums=digest(DATA / "SHA256SUMS"),
            protocol=CFG,
        ),
    )
    contexts, initial, implicit = build(out)
    ref = initial[ca_index()]
    rows, frames = [], []
    velocity_ref = {}

    def launch(arm, b, j, coords, kind="shoot"):
        rs = seed(0 if kind == "dev" else 10, b, j)
        key = arm if arm in CFG["models"] else "explicit"
        gpu = contexts[key]
        with timed(out, kind, arm, b, j, rs, END):
            velocity = maxwell(gpu.mass, rs)
            x0, v0, xyz, en = gpu.shoot(coords, velocity)
            start = implicit if key != "explicit" else initial[:PROTEIN]
            dx = float(np.max(np.abs(x0 - start)))
            if dx > 2e-6:
                raise ValueError("changed protein coordinates")
            batch = "dev" if kind == "dev" else ("explicit" if key == "explicit" else "implicit")
            previous = velocity_ref.setdefault((batch, b, j), v0)
            dv = float(np.max(np.abs(previous - v0)))
            if dv > 1e-5:
                raise ValueError("changed protein velocity")
            rows.append(
                dict(
                    id=len(frames),
                    arm=arm,
                    block=b,
                    draw=j,
                    seed=rs,
                    x_hash=fingerprint(x0),
                    v_hash=fingerprint(v0),
                    dx_nm=dx,
                    dv_nm_ps=dv,
                    u0=en[0],
                    k0=en[1],
                    u1=en[2],
                    k1=en[3],
                )
            )
            frames.append(xyz.astype(np.float32))
        return xyz

    dev = np.array([launch("dev", 0, j, initial, "dev") for j in range(CFG["n_dev"])])
    maxima = aligned_rmsd(dev, ref).max(1)
    radius = float(np.median(maxima))
    dump(
        out / "freeze.json",
        dict(
            frozen=datetime.now().astimezone().isoformat(),
            radius_nm=radius,
            dev_maxima_nm=maxima.tolist(),
            inputs=digest(out / "inputs.json"),
            models=digest(out / "models.json"),
            starts=digest(out / "start.npz"),
        ),
    )
    print("Frozen radius", radius, flush=True)
    baths = {key: [] for key in ARMS}
    envrows = []
    for b in range(CFG["blocks"]):
        prepared = {}
        for i, key in enumerate(ARMS):
            group = key[:-1]
            rs = seed(1, b, i)
            with timed(out, "prepare", key, b, -1, rs, CFG[group + "_prep_steps"]):
                pos, energy = contexts[group].prepare(initial, group, rs)
                prepared[key] = pos
                region = slice(WATER, None) if group == "water" else slice(PROTEIN, WATER)
                baths[key].append(pos[region].astype(np.float32))
                envrows.append(
                    dict(
                        block=b,
                        arm=key,
                        seed=rs,
                        potential_kj_mol=energy,
                        hash=fingerprint(baths[key][-1]),
                    )
                )
        for j in range(CFG["draws"]):
            for arm in np.roll(ARMS, (b + j) % len(ARMS)).tolist():
                launch(arm, b, j, prepared[arm])
            if j == 0:
                launch("repeat", b, j, prepared["water0"])
            if j < CFG["protocol_draws"]:
                launch("explicit", b, j, initial)
                for arm in np.roll(list(CFG["models"]), (b + j) % 3).tolist():
                    launch(arm, b, j, implicit)
        print("block", b + 1, len(rows), round(time.perf_counter() - t, 2), flush=True)
    with timed(out, "save", "all"):
        if versions != output_digest(HERE, files):
            raise ValueError("source changed during run")
        np.savez_compressed(out / "baths.npz", **baths)
        np.savez_compressed(out / "frames.npz", ca=np.asarray(frames))
        table(out / "runs.csv", rows)
        table(out / "environments.csv", envrows)
    artifacts = sorted(f.name for f in out.iterdir() if f.is_file())
    dump(
        out / "sealed.json",
        dict(
            finished=datetime.now().astimezone().isoformat(),
            wall_s=time.perf_counter() - t,
            cpu_s=time.process_time() - c,
            gpu_count=1,
            concurrent_load="uncontrolled",
            fee=None,
            sha256=output_digest(out, artifacts),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    main(parser.parse_args().out.resolve())
