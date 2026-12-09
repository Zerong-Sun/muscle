"""Overlay and audit the existing NG annotation on the reviewed Lu positive-site panel."""

import argparse
import csv
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

from alkali_risk_score import build_risk_report, review_sequences, write_table
from attach_lu_variable_references import LU_DOI, read_sources
from verify_dataset import require

REPO = Path(__file__).resolve().parents[2]
CONDITIONS = {
    "condition_id": "lu-cdr-ph8.5-40c-168h",
    "ph": 8.5,
    "temperature_c": 40,
    "duration_h": 168,
    "buffer": "20 mM Tris plus 10 mM EDTA",
}
METHOD = "tryptic_peptide_mapping_UPLC_QExactive_LCMSMS"
SOURCE = f"https://doi.org/{LU_DOI}"


def audited_sites(rows, source_rows, domains):
    hits = []
    for item in rows:
        name, role = item["antibody"], item["chain"]
        sequence = domains[role][name][0]
        first = int(item["site_position_1based"])
        source_id = item["source_locator"].split("reference ")[-1]
        source = source_rows[source_id]
        value = float(item["stressed_minus_unstressed_deamidation_pp"])
        require(
            1 <= first < len(sequence)
            and int(item["chain_reference_length"]) == len(sequence)
            and int(item["motif_start_1based"]) == first
            and int(item["motif_end_1based_inclusive"]) == first + 1
            and item["motif"] == sequence[first - 1 : first + 1] == source["motif"]
            and item["source_url"] == SOURCE
            and item["sequence_scope"] == "verified_variable_domain_reference"
            and source["mab"] == name
            and source["chain"] == role
            and int(source["sequence_position_1based"]) == first
            and item["reported_position"] == source["source_numbered_position"]
            and item["observation_kind"] == "measured_positive"
            and source["endpoint"] == "deamidation"
            and source["source_table"] == "S2"
            and source["assignment_ambiguous"] == "False"
            and source["target_kind"] == "point"
            and value == float(source["target_value"]) >= 2
            and item["assay"] == source["readout_protocol"] == METHOD
            and float(item["exposure_ph"]) == float(source["pH"]) == CONDITIONS["ph"]
            and float(item["exposure_temperature_c"])
            == float(source["temperature_C"])
            == CONDITIONS["temperature_c"]
            and float(item["exposure_duration_h"])
            == float(source["duration_h"])
            == CONDITIONS["duration_h"],
            f"{source_id} does not match the reviewed local site and assay",
        )
        templates = review_sequences({role: sequence}, CONDITIONS)
        hits.append(
            {
                **item,
                "exact_ng_hint_hit": any(
                    row["start"] == first
                    and row["end"] == first
                    and row["mechanism_or_axis"] == "asn_deamidation_context"
                    for row in templates
                ),
            }
        )
    require(
        len(hits) == len({row["observation_id"] for row in hits}) == 38,
        "Expected 38 unique reviewed positive observations",
    )
    return hits


def overlay_case(row, sequence):
    role = row["chain"]
    first = int(row["site_position_1based"])
    return {
        "case_id": f"local-domain-{row['observation_id']}",
        "conditions": dict(CONDITIONS),
        "chains": [{"chain_id": role, "sequence": sequence}],
        "endpoints": [
            {
                "axis": "chemical_global_or_site",
                "endpoint_id": "igg_chemical_delta_deamidation",
                "site_id": f"{role}:{row['reported_position']}",
                "site": {
                    "chain_id": role,
                    "start": first,
                    "end": first,
                    "sequence": sequence[first - 1],
                },
                "scope": "site",
                "reference": "stressed minus unstressed modification at mapped site",
                "condition_id": CONDITIONS["condition_id"],
                "prediction": float(row["stressed_minus_unstressed_deamidation_pp"]),
                "measurement_kind": "raw",
                "unit": "percentage_points",
                "calibration_status": "measured",
                "support_status": "supported",
                "evidence_tier": "C_local_measured",
                "provenance": {
                    "source": SOURCE,
                    "source_locator": row["source_locator"],
                    "source_observation_id": row["observation_id"],
                    "sequence_scope": row["sequence_scope"],
                    "readout": METHOD,
                },
            }
        ],
        "include_total": True,
    }


def json_out(path, data):
    path.write_text(
        json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sites", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    with args.sites.open(encoding="utf-8", newline="") as stream:
        measurements = list(csv.DictReader(stream))
    source_rows, vh, vl = read_sources(REPO)
    domains = {"VH": vh, "VL": vl}
    audit = audited_sites(measurements, source_rows, domains)
    n_hits = sum(row["exact_ng_hint_hit"] for row in audit)
    selected = next(row for row in audit if row["observation_id"] == "ob-bae63fffbbd04facafbc01d9")
    overlay = overlay_case(selected, domains[selected["chain"]][selected["antibody"]][0])
    report = build_risk_report(overlay)
    output = args.output_directory
    output.mkdir(parents=True, exist_ok=True)
    json_out(
        output / "lu_positive_site_coverage.json",
        {
            "source": SOURCE,
            "input_sha256": sha256(args.sites.read_bytes()).hexdigest(),
            "conditions": CONDITIONS,
            "method": METHOD,
            "scope": "38 exactly mapped, previously selected LC-MS/MS positive CDR sites only",
            "matching": "Exact variable-domain residue of the existing NG review hint",
            "positive_sites": len(audit),
            "covered_positive_sites": n_hits,
            "selected_positive_site_coverage": n_hits / len(audit),
            "positive_motif_counts": dict(Counter(row["motif"] for row in audit)),
            "estimable": ["coverage_in_this_selected_positive_panel"],
            "unavailable": [
                "precision",
                "false_positive_rate",
                "calibration",
                "variant_or_protein_integrity",
            ],
        },
    )
    with (output / "lu_positive_site_coverage.tsv").open("w", encoding="utf-8", newline="") as h:
        writer = csv.DictWriter(h, audit[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(audit)
    json_out(output / "lu_measured_domain_input.json", [overlay])
    json_out(output / "lu_measured_domain_overlay.json", [report])
    write_table([report], output / "lu_measured_domain_overlay.tsv")


if __name__ == "__main__":
    main()
