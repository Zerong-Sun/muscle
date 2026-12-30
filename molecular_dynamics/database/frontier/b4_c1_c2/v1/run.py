"""Run V1 one arm per process with timing and no reuse across arms."""

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
sys.path.insert(0, str(ROOT))


def propagate(gpu, x, velocity):
    import numpy as np
    from molecular_dynamics.database.frontier.c5.v1.physical.physics import POS, VEL, unit

    gpu.start(x, velocity)
    frames = []
    for i in range(5):
        gpu.integrator.step(10)
        state = gpu.ctx.getState(positions=True, velocities=i == 4, energy=i == 4)
        pos = state.getPositions(asNumpy=True).value_in_unit(POS)
        frames.append(pos[gpu.ca])
    v = state.getVelocities(asNumpy=True).value_in_unit(VEL)
    e = (state.getKineticEnergy() + state.getPotentialEnergy()).value_in_unit(
        unit.kilojoule_per_mole
    )
    if not np.isfinite(e) or not np.isfinite(v).all() or not np.isfinite(pos).all():
        raise ValueError("nonfinite state")
    return np.array(frames), pos.copy(), v.copy(), e


def pair_run(s, gpu, initial, baths, sigma, arm, pair, dest):
    import numpy as np
    from molecular_dynamics.database.frontier.c5.v1.physical.physics import maxwell

    t = perf_counter()
    n_side = s.ARMS[arm]
    n = 2 * n_side
    ref = initial[gpu.ca]
    roots = []
    for i in range(n):
        x = initial.copy()
        x[584:] = baths[i // n_side][pair]
        velocity = maxwell(gpu.mass, s.seed(arm, pair, 0, i))
        roots.append(propagate(gpu, x, velocity))
    first = perf_counter()
    prefix = np.array([r[0] for r in roots])
    parents, pw = s.allocate(s.aligned_rmsd(prefix[:, -1], ref), arm, pair)
    allocated = perf_counter()
    suffix = []
    meta = []
    for j, ix in enumerate(parents):
        _, x, v, e = roots[ix]
        unit = s.direction(x[gpu.ca], ref, sigma[gpu.ca])
        noise, shift, proj, ratio = s.refresh(arm, s.seed(arm, pair, 2, j), unit, gpu.ca, sigma)
        tail, _, _, energy = propagate(gpu, x, 0.8 * v + 0.6 * noise)
        suffix.append(tail)
        meta.append([shift, proj, ratio, e, energy])
    propagated = perf_counter()
    paths = np.concatenate([prefix[parents], np.array(suffix)], axis=1)
    values, native = s.observables(paths, ref)
    info = np.array(meta)
    path = dest / f"pair-{pair:02d}.npz"
    with path.open("xb") as f:
        np.savez_compressed(
            f,
            arm=arm,
            pair=pair,
            prefix=prefix,
            suffix=suffix,
            parent=parents,
            root_seed=np.array([s.seed(arm, pair, 0, i) for i in range(n)], dtype=np.uint64),
            refresh_seed=np.array([s.seed(arm, pair, 2, i) for i in range(n)], dtype=np.uint64),
            root_energy=[r[3] for r in roots],
            group_weight=pw,
            shift=info[:, 0],
            project=info[:, 1],
            ratio=info[:, 2],
            energy=info[:, 3:],
            scores=values,
        )
    s.validate_archive(path)
    sha = s.digest(path)
    end = perf_counter()
    return dict(
        pair=pair,
        c5_block=pair + 24,
        prefix_s=first - t,
        allocate_s=allocated - first,
        refresh_and_suffix_s=propagated - allocated,
        score_and_archive_s=end - propagated,
        elapsed_s=end - t,
        native=native,
        roots=n,
        surviving_roots=len(set(parents)),
        steps=100 * n,
        sha256=sha,
    )


def worker(arm, block, dest):
    t = perf_counter()
    import numpy as np
    import openmm
    import study as s
    from molecular_dynamics.database.frontier.c5.v1.physical.physics import Context, templates

    dest.mkdir(parents=True, exist_ok=False)
    inputs = s.check_sources()
    initial, mass = s.anchors()
    with np.load(s.RAW / "baths.npz") as data:
        baths = [data["water0"], data["water1"]]
    gpu = Context(templates()[0])
    np.testing.assert_array_equal(gpu.mass, mass)
    expected = json.loads((s.RAW / "models.json").read_text())["systems"]["explicit"]
    assert expected["system_hash"] == gpu.system_hash
    assert expected["properties"] == gpu.info
    sigma = np.sqrt(0.00831446261815324 * 300 / gpu.mass)
    prepared = perf_counter()
    rows = []
    for pair in range(block, 48, 4):
        rows.append(pair_run(s, gpu, initial, baths, sigma, arm, pair, dest))
        print(arm, block, pair, round(perf_counter() - t, 3), flush=True)
    s.save_json(
        dest / "ledger.json",
        dict(
            arm=arm,
            block=block,
            setup_s=prepared - t,
            elapsed_s=perf_counter() - t,
            system=gpu.system_hash,
            properties=gpu.info,
            inputs=inputs,
            openmm=openmm.__version__,
            numpy=np.__version__,
            pairs=rows,
        ),
    )


def run(dest):
    import study as s

    t = perf_counter()
    dest.mkdir(parents=True, exist_ok=False)
    checks = s.check_sources()
    sources = {k: s.digest(HERE / k) for k in ("run.py", "study.py", "PROTOCOL.md")}
    s.save_json(
        dest / "freeze.json",
        dict(
            inputs=checks,
            root=s.ROOT,
            sources=sources,
            arms=s.ARMS,
            python=sys.version,
            threshold=s.BOUNDARY,
        ),
    )
    ledger = []
    for block in range(4):
        order = list(s.ARMS)
        for arm in order[block:] + order[:block]:
            path = dest / f"{arm}-{block}"
            launch = perf_counter()
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(HERE / "run.py"),
                    "--arm",
                    arm,
                    "--block",
                    str(block),
                    "--out",
                    str(path),
                ],
                check=True,
            )
            elapsed = perf_counter() - launch
            ledger.append(
                dict(arm=arm, block=block, cold_s=elapsed, ledger=s.digest(path / "ledger.json"))
            )
            s.save_json(path / "parent.json", ledger[-1])
    s.save_json(
        dest / "wall.json",
        dict(elapsed_s=perf_counter() - t, ledger=ledger, freeze=s.digest(dest / "freeze.json")),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--arm")
    cli.add_argument("--block", type=int)
    cli.add_argument("--out", type=Path, default=HERE / "results/2026-12-30/V1")
    args = cli.parse_args()
    if os.environ.get("OPENMM_PLUGIN_DIR"):
        raise RuntimeError("use stock OpenMM")
    if args.arm:
        worker(args.arm, args.block, args.out)
    else:
        run(args.out)
