"""Assess saved frames of paired short launches with the locked B1 projection."""

import csv
import hashlib
import json
import sys
import time
from pathlib import Path

import mdtraj as md
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import binomtest

HERE = Path(__file__).resolve().parent
V1 = HERE.parents[1] / "v1"
SOURCE = V1 / "results/2026-12-29/03-md"
INTERNAL = HERE.parents[2] / "internal"
sys.path.insert(0, str(V1))
import features as f  # noqa:E402


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def water_count(protein, waters, box):
    length = np.diag(box)
    f.require(np.allclose(box, np.diag(length)) and length.min() > 0.7, "box")
    tree = cKDTree(np.mod(protein.astype(float), length), boxsize=length)
    dist, _ = tree.query(np.mod(waters.astype(float), length))
    return int(np.count_nonzero(dist <= 0.35))


def topology(atoms, pdb):
    top = md.Topology()
    chain = top.add_chain()
    idx = -1
    rows = [
        (line[12:16].strip(), line[76:78].strip())
        for line in pdb.read_text().splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]
    f.require(rows == [(n, s) for n, _, _, s in atoms], "atom order differs from OpenMM")
    for name, i, res, s in atoms:
        if i != idx:
            residue = top.add_residue(res, chain)
            idx = i
        top.add_atom(name, md.element.get_by_symbol(s), residue)
    return top


def project(x, top, model):
    area = f.exposure(md.Trajectory(x, top))
    values, ca = f.geometry(x * 10, top, area)
    f.require(
        np.isfinite(values).all() and np.linalg.norm(np.diff(ca, axis=1), axis=2).max() < 4.5,
        "chain break",
    )
    return (np.rint(values * f.scales()) / f.scales()) @ model["weight"] + model["offset"]


def classify(q, side, steps, cfg):
    signed = q * (2 * side - 1)
    stayed = signed > cfg["buffer"]
    lost = np.flatnonzero(~stayed)
    return dict(
        uninterrupted=bool(stayed.all()),
        first_loss_step=int(steps[lost[0]]) if len(lost) else None,
        terminal_side=bool(stayed[-1]),
        terminal_core=bool(signed[-1] >= cfg["core"]),
        right_censored=bool(stayed.all()),
        minimum_signed_q=float(signed.min()),
        margin=float(signed.min() - cfg["buffer"]),
    )


def score(src, dest):
    t, c = time.perf_counter(), time.process_time()
    plan = read(HERE / "plan.json")
    meta = read(HERE / "inputs/starts.json")
    launch = HERE / "inputs/starts.npz"
    f.require(
        digest(launch) == meta["sha256"] and digest(HERE / "plan.json") == meta["plan"],
        "changed starts",
    )
    with np.load(launch) as z:
        xyz = z["xyz_angstrom"].astype(float) / 10
    cfg = read(V1 / "protocol.json")["primary"]
    paths = [
        HERE / "plan.json",
        HERE / "starts.py",
        HERE / "shoot.py",
        HERE / "inputs/starts.json",
        launch,
        INTERNAL / "system_md.py",
        INTERNAL / "data/1kwgA03.bonds",
        INTERNAL / "data/1kwgA03.pdb",
        V1 / "features.py",
        V1 / "protocol.json",
        SOURCE / "states.json",
        Path(__file__),
    ]
    top = topology(meta["atoms"], INTERNAL / "data/1kwgA03.pdb")
    heavy = np.array([a.element.symbol != "H" for a in top.atoms])
    models = {r["case"]: r["model"] for r in read(SOURCE / "states.json")["cases"]}
    arms, frames, pairs, counts = [], [], [], []
    f.require(
        len(list(src.glob("arm*.npz"))) == 24 == len(list(src.glob("arm*.json"))),
        "incomplete or extra arm",
    )
    costs = []
    for i in range(24):
        file = src / f"arm{i:02d}.npz"
        log = file.with_suffix(".json")
        info = read(log)
        case = meta["cases"][i // 2]
        seed = case["seed"] + i % 2
        f.require(
            all(info[k] == v for k, v in case.items())
            and info["arm"] == i % 2
            and info["random_seed"] == seed,
            "pairing",
        )
        f.require(
            info["code"] == digest(HERE / "shoot.py")
            and info["status"] == "ok"
            and info["sha256"] == digest(file)
            and info["input"] == meta["sha256"]
            and info["plan"] == meta["plan"],
            "incomplete or changed run",
        )
        costs.append(
            dict(
                index=i,
                seed=seed,
                wall_s=info["wall_s"],
                cpu_s=info["cpu_s"],
                gpu_hours=info["gpu_hours"],
                start_time=info["start_time"],
            )
        )
        paths.extend([file, log])
        with np.load(file) as z:
            x, steps, energy = z["protein_nm"], z["steps"], z["energy_kj_mol"]
            w, box = z["water_o_nm"], z["box_nm"]
            f.require(
                x.shape == (12, len(heavy), 3)
                and steps.tolist() == [-100, *range(0, 501, 50)]
                and np.isfinite(energy).all()
                and w.shape[0] == 2,
                "frame or energy",
            )
            model = models[f"1kwgA03_{case['temp']}K"]
            q = project(x, top, model)
            lim = classify(q, case["side"], steps, cfg)
            rot, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
            rot[:, 0] *= np.linalg.det(rot)
            initial = xyz[i // 2]
            q0 = project(((initial - initial.mean(0)) @ rot)[None].astype(np.float32), top, model)[
                0
            ]
            start_water, end_water = [
                water_count(x[j, heavy], w[k], box[k]) for k, j in enumerate([1, -1])
            ]
            arms.append(
                dict(
                    index=i,
                    temp=case["temp"],
                    replica=case["replica"],
                    side=case["side"],
                    frame=case["frame"],
                    seed=seed,
                    original_q=case["original_q"],
                    rotated_q=float(q0),
                    **lim,
                    water_start=start_water,
                    water_end=end_water,
                    water_delta=end_water - start_water,
                )
            )
            frames.extend(
                dict(
                    index=i,
                    step=int(s),
                    ps_from_observation=s * 0.002,
                    q=float(q[k]),
                    energy_kj_mol=float(energy[k]),
                )
                for k, s in enumerate(steps)
            )
    f.require(len({r["seed"] for r in arms}) == 24, "duplicate seed")
    for j, case in enumerate(meta["cases"]):
        ab = arms[j * 2 : j * 2 + 2]
        pairs.append(
            dict(
                temp=case["temp"],
                replica=case["replica"],
                side=case["side"],
                source_frame=case["frame"],
                arm_a=2 * j,
                arm_b=2 * j + 1,
                both_stayed=all(a["uninterrupted"] for a in ab),
                both_terminal_core=all(a["terminal_core"] for a in ab),
                valid_time=False,
                valid_population=False,
                valid_force=False,
            )
        )
    for temp in plan["temperatures_K"]:
        for side in (0, 1):
            p = [a for a in pairs if a["temp"] == temp and a["side"] == side]
            n = len(p)
            f.require({a["replica"] for a in p} == {2, 3, 4} and n == 3, "missing parent")
            k = sum(a["both_stayed"] for a in p)
            ci = binomtest(k, n).proportion_ci(method="exact")
            counts.append(
                dict(
                    temp=temp,
                    side=side,
                    n_parent=n,
                    n_both_stayed=k,
                    fraction=k / n,
                    cp95_low=ci.low,
                    cp95_high=ci.high,
                    n_both_terminal_core=sum(a["both_terminal_core"] for a in p),
                )
            )
    dest.mkdir(parents=True, exist_ok=False)
    for key, rows in [
        ("frames", frames),
        ("arms", arms),
        ("paired", pairs),
        ("conditions", counts),
        ("costs", costs),
    ]:
        with (dest / (key + ".csv")).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    report = dict(
        run=plan["id"],
        protocol="short_local_only",
        valid_time=False,
        valid_population=False,
        valid_force=False,
        sources={str(p.relative_to(INTERNAL.parent)): digest(p) for p in paths},
        outputs={p.name: digest(p) for p in dest.iterdir()},
        max_abs_rotation_dq=max(abs(a["rotated_q"] - a["original_q"]) for a in arms),
        arm_cpu_s=sum(r["cpu_s"] for r in costs),
        arm_sum_wall_s=sum(r["wall_s"] for r in costs),
        score_wall_s=time.perf_counter() - t,
        score_cpu_s=time.process_time() - c,
        numpy=np.__version__,
        mdtraj=md.__version__,
        gpu_hours=0,
    )
    (dest / "audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(counts, report["max_abs_rotation_dq"])


if __name__ == "__main__":
    score(Path(sys.argv[1]).resolve(), Path(sys.argv[2]))
