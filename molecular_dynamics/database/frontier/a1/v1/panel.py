"""Evaluator-only panel. The source list, selectors and unaligned data are sealed together.

Load from the evidence directory offline. With original .pdb files, verify_sources()
replays the extraction against the recorded source digests. No dynamic imports or pickle.
"""

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

EVIDENCE = Path(__file__).with_name("evidence")
AA = dict(
    zip(
        "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
        "ACDEFGHIKLMNPQRSTVWY",
        strict=True,
    )
)


def extract(pdb, selector):
    """Support the panel's integer residue numbering, standard amino acids and one chain."""
    chain = selector["chain"]
    lo, hi = selector.get("alt_b", (1, 0))
    model = 1
    seq, atoms = [], {}
    for line in pdb.decode("ascii").splitlines():
        if line.startswith("MODEL "):
            model = int(line.split()[1])
        if line.startswith("SEQRES") and line[11] == chain:
            seq.extend(AA[name] for name in line[19:].split())
        if model != selector["model"] or not line.startswith("ATOM  "):
            continue
        if line[12:16] != " CA " or line[21] != chain:
            continue
        res = int(line[22:26])
        alt = "B" if lo <= res <= hi else "A"
        if line[16] not in (" ", alt):
            continue
        pos = res - selector["first_author_id"] + 1
        if line[26] != " " or pos in atoms or pos < 1 or seq[pos - 1] != AA[line[17:20]]:
            raise ValueError("Unsupported or inconsistent residue mapping")
        # The original coordinate columns are in Å with three decimal places.
        atoms[pos] = [round(1000 * float(line[j : j + 8])) for j in (30, 38, 46)]
    if not atoms or max(atoms) > len(seq):
        raise ValueError("Unmapped coordinates")
    return {"sequence": "".join(seq), "ca_1e_4_nm": [[k, *atoms[k]] for k in sorted(atoms)]}


def _read(evidence_dir):
    folder = Path(evidence_dir)
    manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
    data = (folder / "ca.json.gz").read_bytes()
    if hashlib.sha256(data).hexdigest() != manifest["archive_sha256"]:
        raise ValueError("Invalid panel coordinate archive")
    return manifest, json.loads(gzip.decompress(data))


def verify_sources(originals, evidence_dir=EVIDENCE):
    """Cross-check the sealed cache against the exact original PDB files, if available."""
    manifest, cache = _read(evidence_dir)
    for code, provenance in manifest["sources"].items():
        raw = (Path(originals) / f"{code}.pdb").read_bytes()
        if hashlib.sha256(raw).hexdigest() != provenance["sha256"]:
            raise ValueError("PDB version differs from frozen version")
        for case in manifest["cases"]:
            for side in ("a", "b"):
                selector = case[side]
                if selector["pdb"] == code:
                    if extract(raw, selector) != cache[case["id"]][side]:
                        raise ValueError("Coordinate extraction mismatch")


def load_panel(evidence_dir=EVIDENCE):
    """Return matched Cα coordinates in nm. Only A and allowed metadata may leave here."""
    manifest, cache = _read(evidence_dir)
    result = []
    seen = set()
    for case in manifest["cases"]:
        key = case["id"]
        if key in seen or case["kind"] not in {"positive", "control"}:
            raise ValueError("Invalid panel case")
        seen.add(key)
        reference = cache[key]["a"]["sequence"]
        xyz = []
        meta = {"interpretation": case["interpretation"]}
        for side in ("a", "b"):
            record = cache[key][side]
            selector = case[side]
            source = manifest["sources"][selector["pdb"]]
            meta[side] = {**selector, **source}
            if reference != record["sequence"] or not set(reference) <= set(AA.values()):
                raise ValueError("Unmatched polymer sequences")
            if hashlib.sha256(reference.encode()).hexdigest() != selector["sequence_sha256"]:
                raise ValueError("Sequence identity differs from frozen version")
            values = np.asarray(record["ca_1e_4_nm"], dtype=float)
            indices = values[:, 0]
            if (
                values.shape[1] != 4
                or not np.isfinite(values).all()
                or not np.equal(values, np.floor(values)).all()
                or not (np.diff(indices) > 0).all()
                or indices[0] < 1
                or indices[-1] > len(reference)
            ):
                raise ValueError("Invalid Cα coordinates or mapping")
            xyz.append(dict(zip(indices.astype(int), values[:, 1:] / 10000, strict=True)))
        sites = sorted(int(i) for i in xyz[0].keys() & xyz[1].keys())
        if len(sites) < 11:
            raise ValueError("Insufficient shared sequence positions")
        a, b = (np.array([table[i] for i in sites]) for table in xyz)
        # Proper rotation only. Domain changes are retained by fitting all shared sites once.
        a -= a.mean(axis=0)
        b -= b.mean(axis=0)
        u, _, vh = np.linalg.svd(b.T @ a)
        u[:, -1] *= np.linalg.det(u @ vh)
        b = b @ u @ vh
        same = case["a"]["pdb"] == case["b"]["pdb"]
        if same != (case["condition_relation"] == "same_dataset"):
            raise ValueError("Source relation mismatch")
        if same and case["a"]["condition"] != case["b"]["condition"]:
            raise ValueError("Inconsistent conditions within a shared experiment")
        result.append(
            {
                "id": key,
                "kind": case["kind"],
                "mechanism": case["mechanism"],
                "condition_relation": case["condition_relation"],
                "sequence": "".join(reference[i - 1] for i in sites),
                "residue_ids": sites,
                "condition_a": case["a"]["condition"],
                "condition_b": case["b"]["condition"],
                "a": a,
                "b": b,
                "private": meta,
            }
        )
    if seen != set(cache):
        raise ValueError("Unmapped panel data")
    return result
