"""Audit binding and local deamidation on the published Herceptin SC stress panel."""

import argparse
import csv
import json
import re
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from alkali_risk_score import review_sequences, sequence_chains

SOURCE = "https://doi.org/10.1016/j.ijbiomac.2026.152614"
CO_STRESSORS = ("Oxidation [% tBHP]", "Glycation [M Glucose]", "Light [lux]")
LOCAL_THRESHOLDS_PP = (2, 5, 10)
BINDING_THRESHOLDS_PERCENT = (50, 80)
EXPOSURE_H = 336


def source_rows(source):
    with source.open(encoding="cp1252", newline="") as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
        groups = [name for name in reader.fieldnames if "_Dea1_" in name]
    if len({row["run"] for row in rows}) != len(rows) or len(groups) != 6:
        raise ValueError("Expected unique study runs and six source deamidation columns")
    selected = [
        row
        for row in rows
        if float(row["pH"]) >= 5.5 and all(float(row[name]) == 0 for name in CO_STRESSORS)
    ]
    if {row["run"] for row in selected} != {"9", "20", "28", "35", "49", "55"}:
        raise ValueError("The source no-co-stress panel differs from the six registered runs")
    selected.sort(key=lambda row: (float(row["Temperature [°C]"]), float(row["pH"])))
    return selected, groups


def percent(row, column):
    value = row[column]
    if not value.endswith("%") or not 0 <= float(value[:-1]) < float("inf"):
        raise ValueError(f"Source run {row['run']} has no valid percentage for {column}")
    return float(value[:-1])


def sequence_sites(columns, chains):
    sites = {}
    for column in columns:
        chain = column[:2]
        residues = [(code, int(position)) for code, position in re.findall(r"([NQ])(\d+)", column)]
        seq = chains[chain]
        if not residues or any(
            not 1 <= pos <= len(seq) or seq[pos - 1] != code for code, pos in residues
        ):
            raise ValueError(f"Panel label {column} does not map to the illustrated mature chain")
        sites[column] = (chain, residues)
    return sites


def panel_observations(source, chains):
    selected, columns = source_rows(source)
    sites = sequence_sites(columns, chains)
    points, neighborhoods = [], []
    controls = [row for row in selected if float(row["pH"]) == 5.5]
    baselines = {row["Temperature [°C]"]: row for row in controls}
    if len(controls) != len(baselines):
        raise ValueError("Expected one pH 5.5 control per temperature")
    for row in selected:
        run = row["run"]
        ph = float(row["pH"])
        temp = float(row["Temperature [°C]"])
        baseline = baselines[row["Temperature [°C]"]]
        block = "moderate" if int(run) <= 32 else "harsh"
        same_block_as_control = (int(run) <= 32) == (int(baseline["run"]) <= 32)
        reference_binding = percent(baseline, "SPR_HER2 [%]")
        binding = percent(row, "SPR_HER2 [%]")
        points.append(
            {
                "run": run,
                "matched_ph5_5_run": baseline["run"],
                "exposure_ph": ph,
                "exposure_temperature_c": temp,
                "exposure_duration_h": EXPOSURE_H,
                "source_design_block": block,
                "same_source_design_block_as_reference": same_block_as_control,
                "spr_her2_pct_of_source_standard": binding,
                "spr_her2_pct_of_matched_run": round(100 * binding / reference_binding, 4),
                "sec_low_molecular_weight_peak_pct": percent(row, "LMW [%]"),
                "sec_high_molecular_weight_peak_pct": percent(row, "HMW [%]"),
                "lc_n30_deamidation_pct": percent(row, "LC_CDR1_Dea1_N030 [%]"),
            }
        )
        if run == baseline["run"]:
            continue
        hints = {
            (item["chain_id"], item["start"])
            for item in review_sequences(chains, {"ph": ph})
            if item["mechanism_or_axis"] == "asn_deamidation_context"
        }
        for column, (chain, residues) in sites.items():
            measured = percent(row, column)
            reference = percent(baseline, column)
            seq = chains[chain]
            neighborhoods.append(
                {
                    "run": run,
                    "matched_ph5_5_run": baseline["run"],
                    "same_source_design_block_as_reference": same_block_as_control,
                    "source_column": column,
                    "chain_id": chain,
                    "reported_members": "+".join(f"{code}{pos}" for code, pos in residues),
                    "site_assignment": "single" if len(residues) == 1 else "grouped",
                    "site_contexts": "+".join(seq[pos - 1 : pos + 1] for _, pos in residues),
                    "source_deamidation_pct": measured,
                    "reference_deamidation_pct": reference,
                    "deamidation_difference_pp": round(measured - reference, 8),
                    "ng_hint_on_reported_member": any((chain, pos) in hints for _, pos in residues),
                }
            )
    return points, neighborhoods


def panel_summary(points, neighborhoods):
    brackets = []
    for temp in sorted({point["exposure_temperature_c"] for point in points}):
        series = [point for point in points if point["exposure_temperature_c"] == temp]
        for target in BINDING_THRESHOLDS_PERCENT:
            for left, right in pairwise(series):
                before = left["spr_her2_pct_of_matched_run"]
                after = right["spr_her2_pct_of_matched_run"]
                if before >= target > after:
                    brackets.append(
                        {
                            "temperature_c": temp,
                            "relative_binding_threshold_percent": target,
                            "nominal_ph_bracket": [left["exposure_ph"], right["exposure_ph"]],
                            "source_runs": [left["run"], right["run"]],
                            "same_source_design_block": (
                                left["source_design_block"] == right["source_design_block"]
                            ),
                        }
                    )
    per_run = {}
    for run in dict.fromkeys(row["run"] for row in neighborhoods):
        candidates = [row for row in neighborhoods if row["run"] == run]
        values = [row["deamidation_difference_pp"] for row in candidates]
        top_effect = max(values)
        top = [row for row in candidates if row["deamidation_difference_pp"] == top_effect]
        per_run[run] = {
            "largest_observed_change": [row["source_column"] for row in top],
            "largest_observed_change_pp": top_effect,
            "largest_observed_change_flagged_by_ng": any(
                row["ng_hint_on_reported_member"] for row in top
            ),
        }
    counts = []
    for target in LOCAL_THRESHOLDS_PP:
        positive = [row for row in neighborhoods if row["deamidation_difference_pp"] >= target]
        flagged = [row for row in neighborhoods if row["ng_hint_on_reported_member"]]
        counts.append(
            {
                "descriptive_threshold_pp": target,
                "reported_groups_at_or_above_threshold": len(positive),
                "reported_groups_flagged": len(flagged),
                "flagged_at_or_above_threshold": sum(
                    row["ng_hint_on_reported_member"] for row in positive
                ),
                "designated_comparisons": len(neighborhoods),
            }
        )
    return {
        "descriptive_binding_brackets": brackets,
        "largest_local_excess_by_run": per_run,
        "measured_group_ng_hint_agreement": counts,
    }


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_csv", type=Path)
    parser.add_argument(
        "sequence_reference", type=Path, help="Risk inputs using Supplementary Fig. S19"
    )
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    references = json.loads(args.sequence_reference.read_text(encoding="utf-8"))
    sequence = sequence_chains(references[0])
    if any(sequence_chains(case) != sequence for case in references):
        raise ValueError("All registered cases must use the same mature chain references")
    points, neighborhoods = panel_observations(args.source_csv, sequence)
    output = args.output_directory
    output.mkdir(parents=True, exist_ok=True)
    write_tsv(output / "ph_profile_readouts.tsv", points)
    write_tsv(output / "covered_site_agreement.tsv", neighborhoods)
    manifest = {
        "source": SOURCE,
        "source_sha256": sha256(args.source_csv.read_bytes()).hexdigest(),
        "sequence_reference_sha256": sha256(args.sequence_reference.read_bytes()).hexdigest(),
        "report_scope": "one product, one public study, six observed runs, no model fitting",
        "group_semantics": (
            "Each source peptide group counts once per exposure. Only listed members can match NG."
        ),
        "threshold_semantics": (
            "Point comparisons at illustrative thresholds. No assay limits or significance tests."
        ),
        "comparison_limitations": (
            "Design blocks differ in some contrasts. No run-level confidence intervals in CSV."
        ),
        **panel_summary(points, neighborhoods),
    }
    (output / "profile_audit.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
