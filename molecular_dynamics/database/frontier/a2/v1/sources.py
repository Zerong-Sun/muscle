"""Read the frozen local archives without importing their simulation engines.

Offsets count frames after flattening the leading NPZ axes, keeping (CA, xyz)
or (packed contacts,) intact. A run is an accounting record with no frames.
Each continuation has its own local clock. Never concatenate starts or pilots.
"""

import csv
import json
import re
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parents[2]
ROOT = BASE.parents[2]
OBS = BASE / "sampling"
INT = BASE / "internal/results"
GEN = BASE / "generation/results"
STOCK = BASE.parents[1] / "gpu/results/v1"
VILLIN = GEN.parent / "villin_four_19001.pdb"
TEMPS = (320, 348, 379, 413, 450)
REVISION = "5e3ed8aec62b689e01751db16275fdcdbc39e47f"
STEP_PS = 0.002
AA = dict(
    zip(
        "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
        "ACDEFGHIKLMNPQRSTVWY",
        strict=True,
    ),
    HSD="H",
    HSP="H",
)


def _csv(path):
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def inputs():
    """Files for the source audit, including code fixing axes, units and clocks."""
    return [
        Path(__file__).with_name("classification.csv"),
        OBS / "source.csv",
        OBS / "extract.py",
        OBS / "observations.npz",
        OBS / "README.md",
        *(INT.parent / "data" / (r["domain"] + ".pdb") for r in _csv(OBS / "source.csv")),
        *(
            INT.parent / name
            for name in (
                "METHODS.md",
                "sources.py",
                "correct.py",
                "baseline.py",
                "system_md.py",
                "summarize.py",
                "pools.py",
            )
        ),
        *(
            INT / name
            for name in (
                "controls.csv",
                "costs.csv",
                "allocation.csv",
                "scores.csv",
                "runs.json.gz",
                "pools.npz",
                "conformations.npz",
            )
        ),
        VILLIN,
        GEN.parent / "produce.py",
        GEN.parent / "archive.py",
        *(
            GEN / name
            for name in (
                "conformations.npz",
                "measurements.json",
                "trials.csv",
                "prepare.csv",
                "states.csv",
            )
        ),
        BASE.parents[1] / "gpu/src/run.py",
        BASE.parents[1] / "data/v1/topol.top",
        *(STOCK / f"ns_stock_{seed}.{ext}" for seed in (101, 202) for ext in ("log", "json")),
    ]


def _path(file):
    return file.relative_to(ROOT).as_posix()


def _identity(domain):
    path = VILLIN if domain == "villin" else INT.parent / "data" / f"{domain}.pdb"
    sites = []
    with path.open() as f:
        for line in f:
            if line.startswith("ENDMDL"):
                break
            if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() == "CA":
                sites.append((line[21], line[22:27].strip(), line[17:21].strip()))
    (chain,) = {site[0] for site in sites}
    seq = "".join(AA[site[2]] for site in sites)
    if len({site[:2] for site in sites}) != len(seq):
        raise ValueError(f"Ambiguous residue map: {domain}")
    group = next(
        row
        for row in _csv(Path(__file__).with_name("classification.csv"))
        if row["root_id"] == domain
    )
    if group["sequence_sha256"] != sha256(seq.encode()).hexdigest():
        raise ValueError(f"CATH sequence mismatch: {domain}")
    return dict(
        family=group["superfamily"] or None,
        topology=group["topology"] or None,
        domain=domain,
        root_id=domain,
        parent_structure=domain,
        chain=chain,
        sequence=seq,
        residue_map=[":".join(site) for site in sites],
        sequence_hash=sha256(seq.encode()).hexdigest(),
    )


def _base(identity, source, method, run_id, log, seed=None, parent=None):
    return dict(
        **identity,
        source=source,
        method=method,
        run_id=run_id,
        parent_id=parent,
        run_log=_path(log),
        seed=seed,
        velocity_seed=None,
        license=None,
        bias="unknown",
        valid_structure=False,
        valid_population=False,
        valid_time=False,
        valid_force=False,
        continuous=False,
        frames=0,
        frame_steps=[],
        timestep_ps=None,
        save_interval_ps=None,
        coordinate_unit=None,
        array_key=None,
        offset=0,
        weight_type=None,
        weight=None,
        wall_s=None,
        rejection_reason=None,
    )


def _contacts(identities):
    path = OBS / "observations.npz"
    with np.load(path) as z:
        for domain, identity in identities.items():
            key = domain + "_bits"
            n = len(identity["sequence"])
            pairs = np.array(np.triu_indices(n, k=4)) + 1
            bits = z[key]
            if (
                bits.dtype != np.uint8
                or bits.shape != (5, 5, 400, (pairs.shape[1] + 7) // 8)
                or not np.array_equal(z[domain + "_ij"], pairs)
            ):
                raise ValueError(f"Contact layout mismatch: {domain}")
            for t, temperature in enumerate(TEMPS):
                for replica in range(5):
                    rid = f"sampling/{domain}/{temperature}/{replica}"
                    # Frame numbers are save ordinals, not integrator steps.
                    row = _base(identity, "sampling", "mdCATH", rid, OBS / "source.csv")
                    row.update(
                        kind="contacts",
                        precision="packed_bool",
                        record_id=rid,
                        data_path=_path(path),
                        array_key=key,
                        offset=(5 * t + replica) * 400,
                        frames=400,
                        temperature_K=temperature,
                        continuous=True,
                        frame_steps=list(range(400)),
                        save_interval_ps=1000.0,
                        version=REVISION,
                        protocol="ACEMD NVT; Langevin thermostat; no restraints",
                        timestep_ps=0.004,
                        bias="unbiased",
                        license="CC-BY-4.0",
                        force_field="CHARMM22*",  # As recorded in internal/METHODS.md, §data.
                        integrator=None,
                        solvent="TIP3P",
                    )
                    yield row


def _local(identity, source, op, rid, log, seed, parent=None):
    row = _base(identity, source, op, rid, log, seed, parent)
    row.update(version="OpenMM 8.6.1")
    if identity["domain"] == "villin":
        row.update(
            protocol="NVE;300K_initial_velocity",
            force_field="amber99sb",
            temperature_K=300,
            solvent="TIP3P",
            integrator="Verlet",
        )
    else:
        row.update(
            protocol="friction_10/ps" if op == "prep" else "friction_1/ps",
            force_field="ff14SB",
            temperature_K=320,
            solvent="OBC2",
            integrator="LangevinMiddle",
        )
    return row


def _geometry(x):
    """Minimal CA sanity filter in nm. No claim of atom-level physical validity."""
    if not np.isfinite(x).all() or (np.linalg.norm(np.diff(x, axis=-2), axis=-1) > 0.45).any():
        return False
    i, j = np.triu_indices(x.shape[-2], 1)
    return bool((np.linalg.norm(x[..., i, :] - x[..., j, :], axis=-1) >= 0.25).all())


def _coordinates(base, kind, rid, path, key, offset, values, steps=(), reason=None, **extra):
    frames = len(values)
    if not frames or values.shape != (frames, len(base["sequence"]), 3):
        raise ValueError(f"Coordinate layout mismatch: {rid}")
    if steps and frames != len(steps):
        raise ValueError(f"Time axis mismatch: {rid}")
    row = dict(
        base,
        kind=kind,
        record_id=rid,
        data_path=_path(path),
        array_key=key,
        offset=offset,
        frames=frames,
        precision=values.dtype.name,
        coordinate_unit="nm",
        **extra,
    )
    if not reason and not _geometry(values):
        reason = "ca_geometry"
    row.update(valid_structure=not reason, rejection_reason=reason)
    if steps:
        row.update(frame_steps=steps, timestep_ps=STEP_PS, bias="unbiased")
        if frames > 1:
            (interval,) = set(np.diff(steps).tolist())
            if interval <= 0:
                raise ValueError(f"Invalid frame order: {rid}")
            row.update(continuous=True, save_interval_ps=interval * STEP_PS, valid_time=not reason)
    return row


def _controls(identities, z):
    path = INT / "conformations.npz"
    for item in _csv(INT / "controls.csv"):
        domain, op, seed = item["domain"], item["op"], int(item["seed"])
        prep = op == "prep"
        rid = f"internal/{domain}/{op}"
        base = _local(
            identities[domain],
            "internal",
            op,
            rid,
            INT / "runs.json.gz",
            seed,
            None if prep else f"internal/{domain}/prep",
        )
        key = domain + ("_initial" if prep else "_refs")
        index = 0 if prep else int(op[-1]) - 1
        values = z[key][None] if prep else z[key][index]
        steps = [int(item["steps"])] if prep else list(range(100, int(item["steps"]) + 1, 100))
        yield _coordinates(
            base,
            "preparation" if prep else "reference",
            rid,
            path,
            key,
            index * len(values),
            values,
            steps,
            wall_s=float(item["process_s"]),
            velocity_seed=seed,
        )
    for index, seed in enumerate((101, 202)):
        rid = f"internal/villin/ns_stock_{seed}"
        log = STOCK / f"ns_stock_{seed}.log"
        meta = json.loads(log.with_suffix(".json").read_text())
        if (meta["variant"], meta["version"], meta["seed"], meta["steps"]) != (
            "stock",
            "8.6.1",
            seed,
            500000,
        ):
            raise ValueError(f"Villin protocol mismatch: {rid}")
        match = re.search(r"(?m)^\s*([\d.]+)\s+real\b", log.read_text())
        if match is None:
            raise ValueError(f"No process time: {log}")
        base = _local(identities["villin"], "internal", "ns_stock", rid, log, seed)
        yield _coordinates(
            base,
            "reference",
            rid,
            path,
            "villin_refs",
            index * 20,
            z["villin_refs"][index],
            list(range(25000, 500001, 25000)),
            wall_s=float(match.group(1)),
            velocity_seed=seed,
        )


def _pools(identities, pools):
    # One coordinate per archived pool entry. Multiple selection runs can share this parent.
    for key, values in pools.items():
        if key.endswith("_eligible"):
            continue
        domain, mode, seed = key.split("_")
        rid = f"internal/pool/{key}"
        parent = None if domain == "villin" else f"internal/{domain}/prep"
        base = _local(
            identities[domain], "internal", mode, rid, INT / "runs.json.gz", int(seed), parent
        )
        eligible = pools[key + "_eligible"]
        if eligible.shape != (len(values),) or eligible.dtype != np.bool_:
            raise ValueError(f"Invalid screening flags: {key}")
        for i, ok in enumerate(eligible):
            yield _coordinates(
                base,
                "candidate",
                f"{rid}/{i}",
                INT / "pools.npz",
                key,
                i,
                values[i : i + 1],
                reason=None if ok else "pool_screen",
            )


def _branch(base, z, key, i, parent, velocity_seed, steps, pilot=None):
    """A projected start and the saved part of its subsequent MD are separate evidence."""
    path = (GEN if base["source"] == "generation" else INT) / "conformations.npz"
    branch = f"{base['run_id']}/{i}"
    weights = z[key + "_start_weights"]
    xyz = key + "_xyz"
    coordinates = z[xyz]
    if len(steps) < 2 or len(coordinates) != len(weights) * len(steps):
        raise ValueError(f"Wrong number of saved frames: {branch}")
    weight = float(weights[i])
    offset = i * len(steps)
    if not np.isclose(z[key + "_weights"][offset : offset + len(steps)].sum(), weight):
        raise ValueError(f"Archived branch weight mismatch: {branch}")
    placed = key + "_placed"
    yield _coordinates(
        base, "placed", branch + "/placed", path, placed, i, z[placed][i : i + 1], parent_id=parent
    )
    previous = branch + "/placed"
    if pilot is not None:
        if pilot <= 0 or pilot >= steps[0]:
            raise ValueError(f"Invalid pilot boundary: {branch}")
        # A single frozen pilot endpoint has no within-segment time difference.
        yield _coordinates(
            base,
            "pilot",
            branch + "/pilot",
            path,
            key + "_pilot",
            i,
            z[key + "_pilot"][i : i + 1],
            [pilot],
            parent_id=previous,
            velocity_seed=velocity_seed,
        )
        previous = branch + "/pilot"
    yield _coordinates(
        base,
        "segment",
        branch + "/md",
        path,
        xyz,
        offset,
        coordinates[offset : offset + len(steps)],
        steps,
        parent_id=previous,
        velocity_seed=velocity_seed,
        weight=weight,
        weight_type="branch_estimator",
    )


def _account(base, file, cost, passed):
    return dict(
        base,
        kind="run",
        record_id=base["run_id"],
        data_path=_path(file),
        wall_s=float(cost),
        rejection_reason=None if int(passed) else "local_four_metrics",
    )


def _internal(identities):
    passed = {
        (r["domain"], r["op"]): r["pass_all"]
        for r in _csv(INT / "scores.csv")
        if r["target"] == "local" and r["stage"] == "xyz"
    }
    states = defaultdict(list)
    for row in _csv(INT / "allocation.csv"):
        states[row["domain"], row["op"]].append(row)
    with np.load(INT / "conformations.npz") as z, np.load(INT / "pools.npz") as p:
        yield from _controls(identities, z)
        pools = dict(p)
        yield from _pools(identities, pools)
        for run in _csv(INT / "costs.csv"):
            domain, op, seed = run["domain"], run["op"], int(run["seed"])
            rid, key = f"internal/{domain}/{op}", f"{domain}_{op}"
            parent = None if domain == "villin" else f"internal/{domain}/prep"
            base = _local(
                identities[domain], "internal", op, rid, INT / "runs.json.gz", seed, parent
            )
            yield _account(base, INT / "costs.csv", run["process_s"], passed[domain, op])
            mode = op.removesuffix("_b")
            pool = {
                "elastic": "elastic",
                "quick": "elastic",
                "bridge": "bridge",
                "cross": "cross",
            }.get(mode, "adaptive")
            pool_key = f"{domain}_{pool}_{seed}"
            if len(states[domain, op]) != int(run["k"]):
                raise ValueError(f"Branch count mismatch: {rid}")
            for state in states[domain, op]:
                i = int(state["state"]) - 1
                candidate = rid
                if state["proposal"]:
                    j = int(state["proposal"])
                    candidate = f"internal/pool/{pool_key}/{j}"
                    if not pools[pool_key + "_eligible"][j] or not np.array_equal(
                        z[key + "_raw"][i], pools[pool_key][j]
                    ):
                        raise ValueError(f"Wrong proposal parent: {candidate}")
                # Match correct.py exactly. No saved pilot or proposal enters this time series.
                pilot = int(state["pilot_steps"])
                steps = np.linspace(pilot, int(state["steps"]), 6, dtype=int)[1:].tolist()
                yield from _branch(base, z, key, i, candidate, seed * 10 + i + 1, steps, pilot)


def _generation(identity):
    states = defaultdict(list)
    for r in _csv(GEN / "states.csv"):
        step = int(r["step"])
        if not np.isclose(step * STEP_PS, float(r["ps"])):
            raise ValueError("Unexpected generation time unit")
        states[r["run"], int(r["i"])].append(step)
    starts = defaultdict(list)
    for r in _csv(GEN / "prepare.csv"):
        starts[r["run"]].append(r)
    path = GEN / "conformations.npz"
    with np.load(path) as z:
        for run in _csv(GEN / "trials.csv"):
            arm, seed = run["arm"], int(run["seed"])
            key = f"{arm}_{seed}"
            rid = f"generation/villin/{key}"
            base = _local(identity, "generation", arm, rid, GEN / "measurements.json", seed)
            yield _account(base, GEN / "trials.csv", run["wall_s"], run["pass_all"])
            if len(starts[key]) != int(run["k"]):
                raise ValueError(f"Branch count mismatch: {rid}")
            for start in starts[key]:
                i = int(start["i"])
                parent = rid
                if arm not in ("single", "replica"):
                    parent = f"{rid}/raw/{start['id']}"
                    raw = key + "_raw"
                    yield _coordinates(
                        base, "candidate", parent, path, raw, i, z[raw][i : i + 1], parent_id=rid
                    )
                yield from _branch(
                    base, z, key, i, parent, int(start["velocity_seed"]), states[key, i]
                )


def records():
    identities = {r["domain"]: _identity(r["domain"]) for r in _csv(OBS / "source.csv")}
    yield from _contacts(identities)
    identities["villin"] = _identity("villin")
    yield from _internal(identities)
    yield from _generation(identities["villin"])
