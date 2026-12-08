"""Extract residue geometry from the reviewed report structures and test fold support."""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi
from audit_report_baseline import STUDIES, TASK
from build_report_structures import ROOT, build, file_record, ranges, write_rows
from verify_dataset import require, verify

DATA = ROOT / "outputs/alkaliprotein"
SNAPSHOT = DATA / "release-v0.6.0"
STRUCTURES = DATA / "report-v0.6.0/structures"
FOLDS = DATA / "audits/public-v0.6.0/homology_fold_assignments.csv"
OUTPUT = DATA / "report-structure-features-v0.6.0"
RADIUS_ANGSTROM = 8.0
NEIGHBOR_FIELD = "ca_neighbors_within_8a_excluding_adjacent"
REFERENCE_LINKS = {"independent_crystal_reference", "same_study_crystal_reference"}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def residue_features(
    structure: gemmi.Structure, mapping: dict[str, str], resolution: str
) -> list[dict]:
    model_number = int(mapping["model_number"])
    model = next(model for model in structure if model.num == model_number)
    asym_id = mapping["label_asym_id"]
    seq_length = int(mapping["sequence_length"])
    ca_atoms = defaultdict(list)
    observed = set()
    for chain in model:
        for residue in chain:
            if residue.subchain != asym_id:
                continue
            position = residue.label_seq
            if position is None or not 1 <= position <= seq_length:
                raise ValueError(f"{structure.name}/{asym_id}: invalid label_seq_id {position}")
            for atom in residue:
                fields = (atom.pos.x, atom.pos.y, atom.pos.z, atom.occ)
                if atom.occ <= 0 or not all(math.isfinite(value) for value in fields):
                    continue
                observed.add(position)
                if atom.name == "CA":
                    ca_atoms[position].append(atom)

    def alternate_order(atom: gemmi.Atom) -> tuple:
        no_alternate = atom.altloc in {"\x00", " ", ".", "?"}
        return (-atom.occ, not no_alternate, atom.altloc, atom.serial)

    ca = {position: min(atoms, key=alternate_order).pos for position, atoms in ca_atoms.items()}
    full = set(range(1, seq_length + 1))
    require(
        ranges(observed) == mapping["position_ranges_with_coordinates"]
        and ranges(full - observed) == mapping["position_ranges_without_coordinates"]
        and len(observed) == int(mapping["position_count_with_coordinates"])
        and ranges(full - ca.keys()) == mapping["position_ranges_without_ca"]
        and len(ca) == int(mapping["position_count_with_ca"]),
        f"{structure.name}/{asym_id}: coverage differs from reviewed mapping",
    )
    contacts = dict.fromkeys(ca, 0)
    for first, second in combinations(sorted(ca), 2):
        if second - first > 1 and ca[first].dist(ca[second]) <= RADIUS_ANGSTROM:
            contacts[first] += 1
            contacts[second] += 1

    return [
        {
            "pdb_id": mapping["pdb_id"],
            "model_number": model_number,
            "label_asym_id": asym_id,
            "label_seq_id": position,
            "assayed_chain_sha256": mapping["assayed_chain_sha256"],
            "any_atom_observed": int(position in observed),
            "ca_observed": int(position in ca),
            NEIGHBOR_FIELD: contacts.get(position),
            "resolution_angstrom": resolution,
        }
        for position in range(1, seq_length + 1)
    ]


def build_geometry(snapshot: Path, source: Path) -> tuple[list[dict], list[dict[str, str]], str]:
    with TemporaryDirectory() as temporary:
        rebuilt = Path(temporary)
        build(snapshot, source / "mmcif", rebuilt)
        manifest = (rebuilt / "bundle_manifest.json").read_bytes()
        require(
            manifest == (source / "bundle_manifest.json").read_bytes(), "Structure manifest drift"
        )
        for name, record in json.loads(manifest)["files"].items():
            require(
                file_record((source / name).read_bytes()) == record, f"Structure file drift: {name}"
            )

        mapping = read_csv(rebuilt / "structure_chain_mapping.csv")
        metadata = {row["pdb_id"]: row for row in read_csv(rebuilt / "structures.csv")}
        structures = {
            pdb_id: gemmi.read_structure(str(rebuilt / row["mmcif_path"]))
            for pdb_id, row in metadata.items()
        }
        unique_chains = {
            (row["pdb_id"], row["model_number"], row["label_asym_id"]): row for row in mapping
        }
        features = []
        for key, row in sorted(unique_chains.items()):
            pdb_id = key[0]
            features.extend(
                residue_features(structures[pdb_id], row, metadata[pdb_id]["resolution_angstrom"])
            )
    return features, mapping, file_record(manifest)["sha256"]


def support(rows: list[dict[str, str]]) -> dict:
    return {
        "observations": len(rows),
        "studies": sorted({row["study_id"] for row in rows}),
        "families": sorted({row["family_id"] for row in rows}),
        "evidence_groups": len({row["evidence_group"] for row in rows}),
    }


def audit_eligibility(tables: dict, mapping: list[dict], fold_rows: list[dict]) -> dict:
    observations = {row["observation_id"]: row for row in tables["observations"]}
    splits = {row["observation_id"]: row for row in tables["splits"]}
    links = defaultdict(set)
    for row in mapping:
        links[row["observation_id"]].add(row["structure_assay_linkage"])
    reference_ids = {oid for oid, types in links.items() if types & REFERENCE_LINKS}
    scoped = {
        oid: {**row, "evidence_group": splits[oid]["evidence_group"]}
        for oid, row in observations.items()
        if row["task_id"] == TASK
        and row["study_id"] in STUDIES
        and row["candidate_status"] == "direct_full_sequence_candidate"
        and row["label_kind"] in {"point", "interval"}
        and splits[oid]["partition"] == "development"
    }
    folds = defaultdict(list)
    for row in fold_rows:
        if row["identity_threshold_pct"] == "40" and row["protocol"] == "leave_study_out":
            if row["observation_id"] in scoped:
                folds[row["fold_id"]].append(row)

    results = []
    for fold_id, rows in sorted(folds.items()):
        train = [scoped[row["observation_id"]] for row in rows if row["assignment"] == "train"]
        test = [scoped[row["observation_id"]] for row in rows if row["assignment"] == "test"]
        if not test:
            continue
        require(
            {row["study_id"] for row in test} == {rows[0]["held_out"]},
            f"{fold_id}: test rows differ from declared held study",
        )
        for field in ("observation_id", "study_id", "evidence_group"):
            require(
                {row[field] for row in train}.isdisjoint(row[field] for row in test),
                f"{fold_id}: development fold crosses {field}",
            )
        require(
            {row["homology_component"] for row in rows if row["assignment"] == "train"}.isdisjoint(
                row["homology_component"] for row in rows if row["assignment"] == "test"
            ),
            f"{fold_id}: development fold crosses homology components",
        )
        train_ref = support([row for row in train if row["observation_id"] in reference_ids])
        test_ref = support([row for row in test if row["observation_id"] in reference_ids])
        blockers = []
        if len(train_ref["studies"]) < 2:
            blockers.append("fewer_than_two_structure_supported_training_studies")
        if not test_ref["observations"]:
            blockers.append("no_structure_supported_test_observation")
        results.append(
            {
                "fold_id": fold_id,
                "held_study": rows[0]["held_out"],
                "baseline_train": support(train),
                "baseline_test": support(test),
                "structure_matched_train": train_ref,
                "structure_matched_test": test_ref,
                "blockers": blockers,
                "eligible": not blockers,
            }
        )

    require(
        len(results) == len(STUDIES) and {r["held_study"] for r in results} == STUDIES,
        "Expected one fold per baseline study",
    )
    return {
        "task_id": TASK,
        "protocol": "existing development-only 40% identity/Pfam-aware leave-study-out folds",
        "minimum_support": "two matched training studies and one matched held-study observation",
        "matched_baseline_observations": sorted(scoped.keys() & reference_ids),
        "mapped_observations_by_task": dict(
            sorted(Counter(observations[oid]["task_id"] for oid in links).items())
        ),
        "mapped_observations_by_partition": dict(
            sorted(Counter(splits[oid]["partition"] for oid in links).items())
        ),
        "outcome_linked_observations_excluded": sorted(links.keys() - reference_ids),
        "reference_matches_by_task": dict(
            sorted(Counter(observations[oid]["task_id"] for oid in reference_ids).items())
        ),
        "eligible_folds": sum(row["eligible"] for row in results),
        "scored_folds": 0,
        "folds": results,
    }


def extract(snapshot: Path, source: Path, folds_path: Path, output: Path) -> None:
    for directory in (snapshot, source, folds_path.parent):
        require(
            not output.resolve().is_relative_to(directory.resolve()),
            "Feature output must be outside all input directories",
        )
    verified = verify(snapshot)
    manifest_hash = file_record((snapshot / "manifest.json").read_bytes())["sha256"]
    fold_manifest = folds_path.with_name("homology_audit.json").read_bytes()
    declared_folds = json.loads(fold_manifest)
    require(declared_folds["snapshot_manifest_sha256"] == manifest_hash, "Fold snapshot mismatch")
    fold_raw = folds_path.read_bytes()
    fold_hash = file_record(fold_raw)["sha256"]
    require(
        declared_folds["table_sha256"][folds_path.name] == fold_hash, "Fold table hash mismatch"
    )

    features, mapping, structure_bundle_hash = build_geometry(snapshot, source)
    with io.StringIO(fold_raw.decode("utf-8"), newline="") as folded:
        eligibility = audit_eligibility(verified, mapping, list(csv.DictReader(folded)))
    eligibility["snapshot_manifest_sha256"] = manifest_hash
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".structure-features-", dir=output) as temporary:
        stage = Path(temporary)
        write_rows(stage / "residue_features.csv", features)
        (stage / "ablation_eligibility.json").write_text(
            json.dumps(eligibility, indent=2) + "\n", encoding="utf-8"
        )
        paths = [stage / "residue_features.csv", stage / "ablation_eligibility.json"]
        manifest = {
            "snapshot_manifest_sha256": manifest_hash,
            "structure_bundle_manifest_sha256": structure_bundle_hash,
            "homology_audit_sha256": file_record(fold_manifest)["sha256"],
            "homology_fold_assignments_sha256": fold_hash,
            "feature_rows": len(features),
            "ca_observed_rows": sum(row["ca_observed"] for row in features),
            "ca_missing_rows": sum(not row["ca_observed"] for row in features),
            "contact_radius_angstrom": RADIUS_ANGSTROM,
            "minimum_sequence_position_separation": 2,
            "unobserved_ca_contact_count": None,
            "observation_join": {
                "structure_mapping_file": "structure_chain_mapping.csv",
                "keys": ["pdb_id", "model_number", "label_asym_id"],
                "assayed_sequence_position": "label_seq_id",
            },
            "alternate_ca_selection": (
                "highest positive occupancy, then blank, then character and atom serial"
            ),
            "files": {path.name: file_record(path.read_bytes()) for path in paths},
        }
        manifest_path = stage / "feature_manifest.json"
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for path in [*paths, manifest_path]:
            path.replace(output / path.name)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, default=SNAPSHOT)
    parser.add_argument("--structures", type=Path, default=STRUCTURES)
    parser.add_argument("--folds", type=Path, default=FOLDS)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    extract(args.snapshot, args.structures, args.folds, args.output)


if __name__ == "__main__":
    main()
