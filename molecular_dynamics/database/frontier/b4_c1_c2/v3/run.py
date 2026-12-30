"""C5 explicit-water first torsion switch. Separate processes for each timed block."""

import argparse
import os
import subprocess
import sys
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent


def propagate(gpu, x, v, idx):
    gpu.start(x, v)
    frames = []
    for k in range(10):
        gpu.integrator.step(25)
        state = gpu.ctx.getState(positions=True, velocities=k == 9, energy=k == 9)
        pos = state.getPositions(asNumpy=True).value_in_unit(phy.POS)
        frames.append(pos[idx])
    velocity = state.getVelocities(asNumpy=True).value_in_unit(phy.VEL)
    energy = (state.getKineticEnergy() + state.getPotentialEnergy()).value_in_unit(
        phy.unit.kilojoule_per_mole
    )
    angles = s.chi(np.array(frames)).astype("f4").astype(float)
    if not (
        np.isfinite(pos).all()
        and np.isfinite(angles).all()
        and np.isfinite(velocity).all()
        and np.isfinite(energy)
    ):
        raise ValueError("nonfinite MD state")
    return angles, pos.copy(), velocity.copy(), energy


def one(dest, gpu, arm, pair, side, x, sigma, idx, source):
    t = perf_counter()
    n = s.ARMS[arm]
    seeds = [s.seed(arm, pair, side, 0, k) for k in range(n)]
    roots = [propagate(gpu, x, phy.maxwell(gpu.mass, a), idx) for a in seeds]
    halfway = perf_counter()
    pre = np.array([a[0] for a in roots])
    distance, res, sign, done = s.progress(pre, source)
    parent, group = s.allocate(arm, pair, side, distance)
    setup = perf_counter()
    post, ca, meta, axes, refresh = [], [], [], [], []
    for k, p in enumerate(parent):
        _, pos, vel, _ = roots[p]
        key = s.seed(arm, pair, side, 2, k)
        atom = idx[res[p], -1]
        axis = s.tangent(pos, idx[res[p]], sign[p])
        shift = arm == "joint" and not done[p] and sign[p] != 0
        noise, bias, z, w = s.draw(key, len(pos), atom, axis, shift)
        angles, xyz, _, energy = propagate(gpu, pos, 0.8 * vel + 0.6 * noise * sigma[:, None], idx)
        post.append(angles)
        ca.append(xyz[gpu.ca])
        meta.append((bias, z, w, energy))
        axes.append(axis)
        refresh.append(key)
    end = perf_counter()
    info = np.array(meta)
    data = dict(
        pre=pre,
        post=np.array(post),
        ca=np.array(ca),
        parent=parent,
        group=group,
        root=np.array(seeds, dtype=np.uint64),
        refresh=np.array(refresh, dtype=np.uint64),
        axis=np.array(axes),
        shift=info[:, 0],
        project=info[:, 1],
        ratio=info[:, 2],
        energy=info[:, 3],
        start_energy=[a[3] for a in roots],
    )
    data["values"] = s.estimate(data, source, x[gpu.ca])[0]
    name = f"p{pair:02d}-{side}.npz"
    with (dest / name).open("xb") as file:
        np.savez_compressed(file, **data)
    with np.load(dest / name, allow_pickle=False) as z:
        for key, value in data.items():
            np.testing.assert_array_equal(z[key], value)
    sha = s.digest(dest / name)
    saved = perf_counter()
    return dict(
        pair=pair,
        archive_index=pair * 3,
        side=side,
        file=name,
        sha=sha,
        roots=n,
        surviving=len(set(parent)),
        steps=500 * n,
        prefix_s=halfway - t,
        select_s=setup - halfway,
        refresh_suffix_s=end - setup,
        archive_s=saved - end,
        elapsed_s=saved - t,
    )


def worker(dest, arm, block):
    t = perf_counter()
    dest.mkdir(parents=True, exist_ok=False)
    s.sources()
    with np.load(s.SOURCE / "start.npz") as data:
        initial, mass = data["explicit"], data["mass"]
    with np.load(s.SOURCE / "baths.npz") as data:
        baths = [data["water0"], data["water1"]]
    gpu = phy.Context(phy.templates()[0])
    np.testing.assert_array_equal(gpu.mass, mass)
    expected = s.read(s.SOURCE / "models.json")["systems"]["explicit"]
    if expected["system_hash"] != gpu.system_hash or expected["properties"] != gpu.info:
        raise RuntimeError("C5 system changed")
    sigma = np.sqrt(0.00831446261815324 * 300 / gpu.mass)
    idx, labels = s.index()
    source = s.origin(initial, idx)
    setup = perf_counter()
    records = []
    for pair in range(block, 15, 3):
        for side in (0, 1):
            x = initial.copy()
            x[584:] = baths[side][pair * 3]
            records.append(one(dest, gpu, arm, pair, side, x, sigma, idx, source))
    s.dump(
        dest / "ledger.json",
        dict(
            arm=arm,
            block=block,
            rows=records,
            system=gpu.system_hash,
            properties=gpu.info,
            openmm=phy.mm.__version__,
            numpy=np.__version__,
            sites=labels,
            source=source.tolist(),
            setup_s=setup - t,
            elapsed_s=perf_counter() - t,
        ),
    )


def run(out):
    t = perf_counter()
    out.mkdir(parents=True, exist_ok=False)
    s.dump(
        out / "freeze.json",
        dict(
            inputs=s.sources(),
            seed=s.SEED,
            python=sys.version,
            source={k: s.digest(HERE / k) for k in ("run.py", "study.py", "PROTOCOL.md")},
            arms=s.ARMS,
        ),
    )
    ledger = []
    for block in range(3):
        names = list(s.ARMS)
        for arm in names[block:] + names[:block]:
            dest = out / f"{arm}-{block}"
            tick = perf_counter()
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(HERE / "run.py"),
                    "--out",
                    str(dest),
                    "--arm",
                    arm,
                    "--block",
                    str(block),
                ],
                check=True,
            )
            cold = perf_counter() - tick
            ledger.append(
                dict(arm=arm, block=block, cold_s=cold, sha=s.digest(dest / "ledger.json"))
            )
            s.dump(dest / "timing.json", ledger[-1])
            print(block, arm, round(cold, 3), round(perf_counter() - t, 3), flush=True)
    s.dump(
        out / "wall.json",
        dict(elapsed_s=perf_counter() - t, ledger=ledger, freeze=s.digest(out / "freeze.json")),
    )


if __name__ == "__main__":
    if os.environ.get("OPENMM_PLUGIN_DIR"):
        raise RuntimeError("stock OpenMM required")
    import study as s
    import numpy as np

    cli = argparse.ArgumentParser()
    cli.add_argument("--arm", choices=s.ARMS)
    cli.add_argument("--block", type=int)
    cli.add_argument("--out", type=Path, default=s.OUT)
    args = cli.parse_args()
    if args.arm:
        from molecular_dynamics.database.frontier.c5.v1.physical import physics as phy

        worker(args.out, args.arm, args.block)
    else:
        run(args.out)
