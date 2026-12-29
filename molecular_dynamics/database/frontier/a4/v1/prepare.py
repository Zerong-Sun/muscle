"""Re-extract the retrospective nine-domain panel from the full local archive."""

import csv
import json
import sys
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
D1 = BASE / "d1/v2/transfer"
EXT = D1 / "runs/2026-12-29-D1-E02"
A2 = BASE / "a2/v1"
ARCHIVE = BASE / "internal/results/conformations.npz"


def sha(file):
    return sha256(file.read_bytes()).hexdigest()


def rows(path):
    with path.open(newline="") as h:
        return list(csv.DictReader(h))


def save(file, items):
    with file.open("x", newline="") as h:
        writer = csv.DictWriter(h, fieldnames=list(items[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(items)


def align(panel, starts, dest):
    import tmtools

    pairs = []
    for a, b in combinations(panel, 2):
        x, y = a["domain"], b["domain"]
        score = tmtools.tm_align(starts[x] * 10, starts[y] * 10, a["sequence"], b["sequence"])
        pairs.append(
            dict(
                a=x,
                b=y,
                tm_a=score.tm_norm_chain1,
                tm_b=score.tm_norm_chain2,
                rmsd_A=score.rmsd,
                alignment_a=score.seqxA,
                alignment_b=score.seqyA,
                aligned=sum("-" not in z for z in zip(score.seqxA, score.seqyA, strict=True)),
                tmtools=tmtools.__version__,
            )
        )
    save(dest / "alignment.csv", pairs)


def extract(dest):
    from ...a2.v1 import sources

    files = [
        A2 / "classification.csv",
        ARCHIVE,
        BASE / "internal/results/controls.csv",
        D1 / "external.csv",
        EXT / "input/prepared.npz",
        EXT / "input/sequences.json",
        EXT / "input/split.csv",
        EXT / "exposure/dates.csv",
        D1 / "reference.py",
    ]
    orig = {r["run_id"]: r for r in sources.records() if r["kind"] == "reference"}
    old = {r["root_id"]: r for r in rows(A2 / "classification.csv") if r["root_id"] != "villin"}
    new = {r["domain"]: r for r in rows(EXT / "input/split.csv")}
    raw = {r["domain"]: r for r in rows(D1 / "external.csv")}
    seqs = json.loads((EXT / "input/sequences.json").read_text())
    starts, samples, simulations, panel = {}, {}, [], []
    with np.load(ARCHIVE) as orig_coords, np.load(EXT / "input/prepared.npz") as external:
        for rec in rows(EXT / "exposure/dates.csv"):
            name = rec["domain"]
            if name in old:
                family = old[name]["superfamily"]
                seq = orig[f"internal/{name}/ref1"]["sequence"]
                expected = old[name]["sequence_sha256"]
                starts[name] = orig_coords[name + "_initial"]
                runs = [(320, 1), (320, 2)]
            else:
                family = new[name]["cath"]
                if raw[name]["cath"] != family or new[name]["training_allowed"] != "0":
                    raise ValueError(name)
                seq = seqs[name]
                expected = new[name]["seq_hash"]
                starts[name] = external[name]
                runs = [(k, j) for k in (320, 348) for j in (1, 2)]
            if sha256(seq.encode()).hexdigest() != expected or starts[name].shape != (len(seq), 3):
                raise ValueError("mismatched domain")
            panel.append(
                dict(
                    domain=name,
                    sequence=seq,
                    sequence_sha256=expected,
                    family=family,
                    topology=family.rsplit(".", 1)[0],
                    parent=name[:4],
                    role=rec["role"],
                    first_release=rec["first_release"],
                    date_source=rec["source"],
                    date_source_sha256=rec["sha256"],
                    classification_source=old[name]["source"] if name in old else raw[name]["url"],
                )
            )
            for temp, i in runs:
                key = f"{name}_{temp}_{i}"
                if name in old:
                    meta = orig[f"internal/{name}/ref{i}"]
                    xyz = orig_coords[meta["array_key"]][i - 1]
                    coord_file = ARCHIVE
                    clock = meta["save_interval_ps"]
                    role = "fit" if i == 1 else "velocity"
                    if not (
                        meta["valid_time"]
                        and meta["valid_structure"]
                        and meta["temperature_K"] == 320
                    ):
                        raise ValueError(key)
                else:
                    folder = EXT / name
                    coord_file = folder / f"{temp}_{i}.npz"
                    files.extend([coord_file, coord_file.with_suffix(".json")])
                    meta = json.loads(coord_file.with_suffix(".json").read_text())
                    if (
                        meta["sha256"] != sha(coord_file)
                        or meta["temperature_K"] != temp
                        or meta["name"] != name
                        or meta["role"] != "evaluation_only"
                    ):
                        raise ValueError(key)
                    with np.load(coord_file) as inp:
                        xyz = inp["xyz"]
                    clock = meta["saved_ps"]
                    role = "external"
                if (
                    xyz.shape != (50, len(seq), 3)
                    or clock != 0.2
                    or meta["force_field"] != "ff14SB"
                    or meta["solvent"] != "OBC2"
                ):
                    raise ValueError(key)
                samples[key] = xyz.astype("float32")
                simulations.append(
                    dict(
                        key=key,
                        domain=name,
                        role=role,
                        temperature_K=temp,
                        seed=meta["seed"],
                        protocol="ff14SB/OBC2",
                        saved_ps=clock,
                        frames=len(xyz),
                        unit="nm",
                        historical_wall_s=meta["wall_s"],
                        data_source=str(coord_file.relative_to(BASE)),
                        sha256=sha(coord_file),
                    )
                )
    dest.mkdir(parents=True, exist_ok=True)
    save(dest / "panel.csv", panel)
    save(dest / "simulations.csv", simulations)
    save(
        dest / "upstream.csv",
        [dict(path=str(p.relative_to(BASE)), size=p.stat().st_size, sha256=sha(p)) for p in files],
    )
    np.savez_compressed(dest / "starts.npz", **starts)
    for k in ("fit", "score"):
        selected = [r["key"] for r in simulations if (r["role"] == "fit") == (k == "fit")]
        np.savez_compressed(dest / f"{k}.npz", **{s: samples[s] for s in selected})
    align(panel, starts, dest)


if __name__ == "__main__":
    extract(Path(sys.argv[1]))
