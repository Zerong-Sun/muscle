"""D1 retrospective: curate a minimal, answer-free panel from A2 and local coordinates."""

import csv
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
ROOT = BASE.parents[2]
INT = BASE / "internal/results"
ARCHIVE = INT / "conformations.npz"
OBS = BASE / "sampling/observations.npz"
OPS = ("plain", "plain_b", "fixed_b")
SEEDS = (17, 29, 43)
ARMS = ("G0", "G1", "G2", "G5-raw")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def table(path, rows):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def dump(path, obj):
    with path.open("x") as f:
        print(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False), file=f)


def check(path, files):
    for name, expected in files.items():
        if sha(path / name) != expected:
            raise ValueError(f"changed input: {name}")


def split(classes):
    folds = {}
    if len(classes) != 5 or len({r["sequence_sha256"] for r in classes.values()}) != 5:
        raise ValueError("duplicate sequence or wrong panel")
    for name, r in classes.items():
        top = r["topology"]
        if not top or not r["superfamily"].startswith(top + "."):
            raise ValueError("unknown CATH group")
        folds.setdefault(top, []).append(name)
    return {
        t: dict(train=sorted(classes.keys() - set(test)), test=sorted(test))
        for t, test in sorted(folds.items())
    }


def allowed(row, domain, kind, seq_hash):
    if not (
        row["kind"] == kind
        and row["root_id"] == domain
        and row["sequence_hash"] == seq_hash
        and row["temperature_K"] == 320
        and row["force_field"] == "ff14SB"
        and row["solvent"] == "OBC2"
        and row["valid_structure"]
        and row["coordinate_unit"] == "nm"
        and not row["valid_population"]
        and not row["valid_force"]
    ):
        raise ValueError(f"invalid supervision: {row['record_id']}")
    if kind == "segment" and (
        not row["valid_time"]
        or row["frame_steps"] != [72, 104, 136, 168, 200]
        or row["timestep_ps"] != 0.002
        or row["save_interval_ps"] != 0.064
    ):
        raise ValueError("unexpected saved segment")


def curate(out):
    # Metadata audit is separate from fitting. No reference coordinates in panel.npz.
    from ...a2.v1 import sources

    index = {r["record_id"]: r for r in sources.records()}
    classes = {
        r["root_id"]: r for r in read(HERE / "classification.csv") if r["root_id"] != "villin"
    }
    plm = json.loads((HERE / "plm/manifest.json").read_text())
    check(HERE / "plm", {"features.npz": plm["features_sha256"]})
    data, lineage, charges = {}, [], []
    with np.load(ARCHIVE) as z, np.load(HERE / "plm/features.npz") as esm:
        for d in sorted(classes):
            prefix = f"internal/{d}/"
            prep = index[prefix + "prep"]
            h = classes[d]["sequence_sha256"]
            allowed(prep, d, "preparation", h)
            a = z[d + "_initial"]
            if plm["sequence_hashes"][d] != h or esm[d].shape != (len(a), 320):
                raise ValueError("feature/sequence mismatch")
            data[d + "_A"] = a
            data[d + "_seq"] = np.array(prep["sequence"])
            data[d + "_esm"] = esm[d]
            for op in ("prep", *OPS, "ref1", "ref2"):
                r = index[prefix + op]
                if op.startswith("ref"):
                    allowed(r, d, "reference", h)
                    if r["frames"] != 50 or not r["valid_time"] or r["seed"] in (22001, 22002):
                        raise ValueError("reference mismatch")
                if op in OPS and r["seed"] != (22001 if op == "plain" else 22002):
                    raise ValueError("unexpected run seed")
                charges.append(
                    dict(
                        domain=d,
                        op=op,
                        seed=r["seed"],
                        wall_s=r["wall_s"],
                        source_id=r["record_id"],
                        kind=r["kind"],
                    )
                )
            for op in OPS:
                run = prefix + op
                segs = [index[f"{run}/{i}/md"] for i in range(4)]
                coords = z[f"{d}_{op}_xyz"]
                for i, r in enumerate(segs):
                    allowed(r, d, "segment", h)
                    if r["array_key"] != f"{d}_{op}_xyz" or r["offset"] != i * 5:
                        raise ValueError("wrong coordinate offset")
                    raw_id = ""
                    if op == "fixed_b":
                        parent = index[f"{run}/{i}/placed"]
                        raw_id = parent["parent_id"]
                        allowed(index[raw_id], d, "candidate", h)
                    lineage.append(
                        dict(
                            domain=d,
                            run=op,
                            record_id=r["record_id"],
                            raw_if_used=raw_id,
                            end_step=200,
                            nm_frame=i * 5 + 4,
                            valid_structure=1,
                            valid_population=0,
                            segment_valid_time=1,
                            raw_valid_time=0 if raw_id else None,
                            valid_force=0,
                            loss="structure_only",
                            sha256=h,
                        )
                    )
                data[f"{d}_{op}"] = coords[4::5]
            data[d + "_raw"] = z[d + "_fixed_b_raw"]
    dump(out / "split.json", split(classes))
    table(out / "lineage.csv", lineage)
    table(out / "acquisition.csv", charges)
    np.savez_compressed(out / "panel.npz", **data)


def schedules(names, costs, arm):
    """Integrate over a common uniform random variable. Never interpolate scores per frame."""
    op = "plain_b" if arm == "G1" else "fixed_b"
    p = {d: min(costs[d, "plain_b"], costs[d, "fixed_b"]) / costs[d, op] for d in names}
    edges = sorted({0.0, 1.0, *p.values()})
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        yield tuple(d for d in names if p[d] >= hi), hi - lo
