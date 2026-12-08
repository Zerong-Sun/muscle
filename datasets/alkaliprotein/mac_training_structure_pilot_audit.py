"""Reconcile the original structure pilot list with reviewed experimental chain matches."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from build_report_views import digest
from mac_training_baselines import read_table
from verify_dataset import require

EXPECTED = {"GH10": "PF00331.28", "GH13": "PF00128.32", "GH6": "PF01341.25", "GH11": "PF00457.26"}
PAPER_XYNR = "https://www.nature.com/articles/s41598-024-57819-z"


def csv_rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def references(family, construct, exact):
    if exact:
        return f"PDB {exact['pdb_id']}", exact["source_url"], "exact_coordinate_reference"
    meta = json.loads(construct["construct_metadata_json"])
    if family == "GH10":
        return "PDB 8Y1M and 8XY0", PAPER_XYNR, "published_crosswalk_anchors"
    if family == "GH6":
        return (
            meta["deposited_protein_accession"],
            meta["deposited_protein_url"],
            "deposited_CDS_portion_of_construct",
        )
    if family == "GH13" and "source_construct_id" in meta:
        patent = meta["source_construct_id"].split(":")[0]
        seq_id = meta["sequence_provenance"].split(",")[0]
        return (
            f"{patent} {seq_id}",
            f"https://patents.google.com/patent/{patent}/en",
            "published_sequence_listing",
        )
    if family == "GH13":
        return (
            "AB051102/Q93I48; PDB 1UD2",
            "https://www.rcsb.org/structure/1UD2",
            "wild_type_anchor",
        )
    return "", "", ""


def disposition(family, route, exact, ready):
    if exact:
        return "exact_chain_covered", "Use mapped experimental chain for chain geometry."
    if route == "assembly_review_multimer":
        return (
            "assembly_review",
            "Retain chain composition; review assay assembly and modifications.",
        )
    if ready:
        return "projected_public_seed_input_ready", "Verified full-query local input."
    if family == "GH10":
        return "public_seed_candidate", "Public domain seed available for local query projection."
    if family in ("GH13", "GH6"):
        return "partial_domain_seed_available", "Single public seed covers a catalytic domain only."
    if family == "GH11":
        return (
            "formal_GH11_input_pending",
            "Separate completed setup uses different GH11 constructs.",
        )
    return "reference_or_msa_review_pending", "Further reference or alignment review required."


def position_summary(matches, family, length):
    domain = next((h for h in matches if h["profile_version"] == EXPECTED.get(family)), None)
    if domain is None:
        return "", "", "", "", ""
    start, end = int(domain["sequence_start_1based"]), int(domain["sequence_end_1based"])
    require(1 <= start <= end <= length, "Invalid position or length")
    return domain["profile_version"], start, end, end - start + 1, (end - start + 1) / length


def audit(root, output, *, mappings=None, evidence=None):
    freeze_path = root / "views/views_manifest.json"
    freeze = json.loads(freeze_path.read_text(encoding="utf-8"))
    evidence = evidence or output
    paths = {
        "original_pilot_manifest": root / "structure/structure_pilot_manifest.csv",
        "original_structure_queue": root / "structure/structure_queue.csv",
        "initial_exact_mappings": root / "structure/reference_chain_mappings.csv",
        "expanded_exact_mappings": mappings
        or root / "structure-catalogue/reference_chain_mappings.csv",
        "verified_pfam_hits": root / "views/pfam_hits.csv",
        "verified_public_seed_manifest": evidence / "public-seeds/manifest.json",
        "gh10_projection_manifest": evidence / "gh10-msa/input_manifest.json",
    }
    pilot = csv_rows(paths["original_pilot_manifest"])
    queue = {row["construct_id"]: row for row in csv_rows(paths["original_structure_queue"])}
    expanded = csv_rows(paths["expanded_exact_mappings"])
    exact = {row["construct_id"]: row for row in expanded}
    initial = {row["construct_id"] for row in csv_rows(paths["initial_exact_mappings"])}
    require(
        len(pilot) == 25 and len(exact) == len(expanded) and initial <= exact.keys(),
        "Unexpected frozen pilot or catalogue coverage",
    )
    hits = defaultdict(list)
    for row in read_table(root / "views", "pfam_hits.csv", freeze):
        hits[row["chain_sha256"]].append(row)
    public_seeds = {
        row["pfam_version"]: row
        for row in json.loads(paths["verified_public_seed_manifest"].read_text(encoding="utf-8"))
    }
    for seed in public_seeds.values():
        require(
            digest(evidence / "public-seeds" / seed["file"]) == seed["sha256"],
            "Public seed checksum changed",
        )

    projection = json.loads(paths["gh10_projection_manifest"].read_text(encoding="utf-8"))
    require(
        projection["frozen_snapshot_manifest_sha256"] == freeze["snapshot_manifest_sha256"],
        "Projected input does not belong to this snapshot",
    )
    task = projection["tasks"]["XynR_T315S"]
    a3m = paths["gh10_projection_manifest"].parent / task["a3m"]
    require(digest(a3m) == task["a3m_sha256"], "GH10 A3M checksum changed")
    reconciliation = []
    for job in pilot:
        cid = job["construct_id"]
        current = queue[cid]
        family = current["family_ids"]
        composition = json.loads(current["chain_composition_json"])
        sha = job["input_fasta_id"]
        if sha:
            require(
                len(composition) == 1 and composition[0]["sequence_sha256"] == sha,
                "Pilot does not match reviewed single-chain identity",
            )
        structure = exact.get(cid)
        if structure:
            require(
                sha == structure["assayed_chain_sha256"], "Coordinate match is for another chain"
            )
        ready = task["construct_id"] == cid and task["sequence_sha256"] == sha
        status, reason = disposition(family, job["model_route"], structure, ready)
        length = int(current["max_chain_length"])
        profile, start, end, span, fraction = position_summary(hits[sha], family, length)
        accession, url, scope = references(family, current, structure)
        seed = public_seeds.get(profile, {})
        assembly = (
            "two chains with disulfide connectivity; formulation assembly remains for review"
            if job["model_route"] == "assembly_review_multimer"
            else "1RWB deposited D2 homo-four-mer; mapped chain geometry available"
            if structure and structure["pdb_id"] == "1RWB"
            else "assay assembly independent of single-chain geometry"
        )
        reconciliation.append(
            {
                **job,
                "construct_name": current["construct_name"],
                "family": family,
                "chain_length": length,
                "public_reference": accession,
                "reference_url": url,
                "reference_scope": scope,
                "expanded_exact_pdb": structure["pdb_id"] if structure else "",
                "assembly_note": assembly,
                "pfam_profile": profile,
                "domain_start_1based": start,
                "domain_end_1based": end,
                "domain_span_residues": span,
                "domain_span_fraction": fraction,
                "public_seed_rows": seed.get("seed_rows", ""),
                "projected_rows_including_query": task["rows"] if ready else "",
                "projected_homolog_covered_residues": task["homolog_covered_residues"]
                if ready
                else "",
                "updated_disposition": status,
                "next_step": reason,
            }
        )

    path = output / "updated_structure_pilot_manifest.csv"
    output.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=reconciliation[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(reconciliation)
    counts = Counter(r["updated_disposition"] for r in reconciliation)
    report = {
        "snapshot_manifest_sha256": freeze["snapshot_manifest_sha256"],
        "inputs": {
            name: {"path": str(path.resolve()), "sha256": digest(path)}
            for name, path in paths.items()
        },
        "pilot_rows": len(pilot),
        "expanded_exact_constructs": len(exact),
        "expanded_exact_structures_distinct_pdb_ids": len({r["pdb_id"] for r in exact.values()}),
        "pilot_rows_with_exact_chain": counts["exact_chain_covered"],
        "pilot_rows_requiring_assembly_review": counts["assembly_review"],
        "unresolved_single_chain_geometry_rows": len(pilot)
        - counts["assembly_review"]
        - counts["exact_chain_covered"],
        "status_counts": dict(counts),
        "updated_manifest_sha256": digest(path),
        "validation_scope": "Static reconciliation and input verification. Domain spans are "
        "existing profile annotations; projected residues are measured separately.",
    }
    (output / "queue_audit.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(dict(counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training_root", type=Path)
    parser.add_argument("audit_output", type=Path)
    parser.add_argument("--experimental-mappings", type=Path)
    parser.add_argument("--evidence-dir", type=Path)
    args = parser.parse_args()
    audit(
        args.training_root,
        args.audit_output,
        mappings=args.experimental_mappings,
        evidence=args.evidence_dir,
    )
