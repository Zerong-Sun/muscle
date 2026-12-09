"""Audit direct integrity endpoints and evaluate the Lu site-severity pilot."""

import argparse
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import mean, median

from attach_lu_variable_references import LU_DOI, read_sources
from audit_homology import MIN_COVERAGE, align_pair
from build_report_views import digest, write_table
from verify_dataset import read_checked_table, require

DOMAINS = ("physical", "chemical")
LU_TASK = "igg_chemical_delta_deamidation"
IDENTITY_THRESHOLDS = (90, 85, 80)
SHRINKAGE_SITES = 5
PREDICTION_FIELDS = (
    "identity_threshold_pct",
    "held_sequence_group",
    "observation_id",
    "construct_id",
    "is_ng",
    "delta_pp",
    "constant_prediction_pp",
    "motif_prediction_pp",
)


def inventory(observations):
    grouped = defaultdict(list)
    for row in observations:
        if row["domain"] in DOMAINS:
            grouped[row["domain"], row["task_id"], row["unit"]].append(row)
    endpoints = []
    for (domain, task, unit), rows in sorted(grouped.items()):
        eligible = [row for row in rows if row["model_eligible"] == "true"]
        studies = len({row["study_id"] for row in eligible})
        if studies >= 2:
            status = "requires_grouped_split_review"
        elif eligible:
            status = "no_independent_study_holdout"
        else:
            status = "no_eligible_observations"
        endpoints.append(
            {
                "domain": domain,
                "task_id": task,
                "unit": unit,
                "observations": len(rows),
                "eligible_observations": len(eligible),
                "eligible_studies": studies,
                "eligible_constructs": len({row["construct_id"] for row in eligible}),
                "eligible_observation_ids": sorted(row["observation_id"] for row in eligible),
                "precluded_by": dict(
                    sorted(
                        Counter(
                            row["eligibility_reason"]
                            for row in rows
                            if row["model_eligible"] == "false"
                        ).items()
                    )
                ),
                "status": status,
            }
        )
    return {
        "status": "requires_grouped_split_review"
        if any(row["eligible_studies"] >= 2 for row in endpoints)
        else "insufficient_comparable_independent_labels",
        "fitted_models": 0,
        "totals": {
            domain: {
                key: sum(row[key] for row in endpoints if row["domain"] == domain)
                for key in ("observations", "eligible_observations")
            }
            for domain in DOMAINS
        },
        "endpoints": endpoints,
        "missing_evidence": (
            "Comparable quantitative physical and chemical outcomes after a specified exposure, "
            "matched to actual assayed constructs and controls across independent studies and "
            "construct groups. Joint scoring needs matched endpoints on the same treated samples."
        ),
    }


def verified_sites(observations, source_rows, variable_domains):
    frozen = {
        row["local_id"]: row
        for row in observations
        if row["source_id"] == LU_DOI and row["task_id"] == LU_TASK
    }
    sites = []
    excluded = Counter()
    for evidence in source_rows.values():
        if evidence["endpoint"] != "deamidation":
            continue
        if evidence["target_kind"] != "point":
            excluded["censored_report_outside_quantitative_positive_panel"] += 1
            continue
        if evidence["source_table"] != "S2":
            excluded["framework_sites_outside_cdr_panel"] += 1
            continue
        if evidence["assignment_ambiguous"] != "False":
            excluded["ambiguous_site_assignment"] += 1
            continue
        record = evidence["record_id"]
        row = frozen[record]
        mapped_sites = json.loads(row["site_measurements_json"])
        assay = json.loads(row["readout_protocol_json"])
        exposure = json.loads(row["exposure_metadata_json"])
        name = evidence["mab"]
        chain = variable_domains[evidence["chain"]][name][0]
        position = int(evidence["sequence_position_1based"]) - 1
        motif = chain[position : position + 2]
        value = float(evidence["target_value"])
        require(
            row["study_id"] == LU_DOI
            and row["sequence_status"] == "reference_only"
            and row["label_kind"] == "point"
            and not row["duplicate_of"]
            and row["unit"] == evidence["unit"] == "percentage_points"
            and row["denominator"]
            == evidence["normalization"]
            == "stressed_minus_unstressed_modification"
            and float(row["value"]) == value >= 2
            and float(row["exposure_ph"]) == float(evidence["pH"]) == 8.5
            and float(row["exposure_temperature_c"]) == float(evidence["temperature_C"]) == 40
            and float(row["exposure_duration_h"]) == float(evidence["duration_h"]) == 168
            and exposure["buffer"] == evidence["buffer"] == "20 mM Tris; 10 mM EDTA"
            and exposure["protein_concentration_mg_ml"] == 1
            and exposure["sample_state"] == evidence["sample_state"] == "soluble_IgG1_H2L2"
            and assay["assay"]
            == evidence["readout_protocol"]
            == "tryptic_peptide_mapping_UPLC_QExactive_LCMSMS",
            f"{record}: frozen site assay does not match the reviewed source protocol",
        )
        require(
            len(mapped_sites) == 1
            and mapped_sites[0]["chain_role"] == evidence["chain"]
            and mapped_sites[0]["reported_position"] == evidence["source_numbered_position"]
            and mapped_sites[0]["scope"] == evidence["target_scope"] == "site"
            and mapped_sites[0]["assignment_ambiguous"] is False
            and 0 <= position < len(chain) - 1
            and motif == evidence["motif"]
            and motif.startswith("N"),
            f"{record}: no unambiguous exact variable-domain site mapping",
        )
        sites.append(
            {
                "antibody": name,
                "construct_id": row["construct_id"],
                "observation_id": row["observation_id"],
                "is_ng": motif == "NG",
                "delta_pp": value,
            }
        )
    require(sites, "No eligible Lu CDR positive sites")
    return sites, dict(sorted(excluded.items()))


def variable_identity(left, right, variable_domains):
    identities = []
    for domain in variable_domains.values():
        hit = align_pair(((left, domain[left][0], left), (right, domain[right][0], right)))
        if hit:
            identities.append(100 * hit["identical_residues"] / hit["paired_residues"])
    return max(identities, default=0)


def groups_by_identity(names, affinities, cutoff):
    parent = {name: name for name in names}

    def root(name):
        while parent[name] != name:
            name = parent[name]
        return name

    for left, right, identity in affinities:
        if identity >= cutoff:
            root_left, root_right = sorted((root(left), root(right)))
            parent[root_right] = root_left
    ids = {name: f"group-{i:02}" for i, name in enumerate(sorted({root(n) for n in names}), 1)}
    return {name: ids[root(name)] for name in names}


def train_context_model(rows):
    baseline = median(row["delta_pp"] for row in rows)
    contextual = {}
    for state in (False, True):
        values = [row["delta_pp"] for row in rows if row["is_ng"] == state]
        count = len(values)
        contextual[state] = (
            (count * median(values) + SHRINKAGE_SITES * baseline) / (count + SHRINKAGE_SITES)
            if count
            else baseline
        )
    return baseline, contextual


def evaluate(sites, groups, cutoff):
    held_by_group = defaultdict(list)
    for row in sites:
        held_by_group[groups[row["antibody"]]].append(row)
    predictions = []
    fold_errors = defaultdict(list)
    fold_train_sizes = []
    for group, held in sorted(held_by_group.items()):
        train = [row for row in sites if groups[row["antibody"]] != group]
        if not train:
            continue
        constant, contextual = train_context_model(train)
        fold_train_sizes.append(len({row["antibody"] for row in train}))
        for row in held:
            predictions.append(
                {
                    "identity_threshold_pct": cutoff,
                    "held_sequence_group": group,
                    **{
                        key: row[key]
                        for key in ("observation_id", "construct_id", "is_ng", "delta_pp")
                    },
                    "constant_prediction_pp": constant,
                    "motif_prediction_pp": contextual[row["is_ng"]],
                }
            )
        fold_errors["constant"].append(mean(abs(r["delta_pp"] - constant) for r in held))
        fold_errors["motif"].append(mean(abs(r["delta_pp"] - contextual[r["is_ng"]]) for r in held))
    return predictions, {
        "identity_threshold_pct": cutoff,
        "sequence_groups": len(held_by_group),
        "largest_group_antibodies": max(Counter(groups.values()).values()),
        "scorable_folds": len(fold_train_sizes),
        "held_site_rows": len(predictions),
        "smallest_training_fold_antibodies": min(fold_train_sizes, default=0),
        "group_macro_mae_pp": {key: mean(values) for key, values in fold_errors.items()},
    }


def run(views, root, output):
    manifest = views / "views_manifest.json"
    tables = json.loads(manifest.read_text(encoding="utf-8"))["tables"]
    observations = read_checked_table(
        views / "observations.csv", tables["observations.csv"], ("observation_id",)
    )
    source_rows, vh, vl = read_sources(root)
    variable_domains = {"VH": vh, "VL": vl}
    sites, excluded = verified_sites(observations, source_rows, variable_domains)
    names = sorted({row["antibody"] for row in sites})
    affinities = [
        (a, b, variable_identity(a, b, variable_domains)) for a, b in combinations(names, 2)
    ]
    predictions, metrics = [], []
    for cutoff in IDENTITY_THRESHOLDS:
        groups = groups_by_identity(names, affinities, cutoff)
        held, scores = evaluate(sites, groups, cutoff)
        predictions.extend(held)
        metrics.append(scores)
    output.mkdir(parents=True, exist_ok=True)
    prediction_table = write_table(output, "lu_site_heldout.csv", PREDICTION_FIELDS, predictions)
    constant, contextual = train_context_model(sites)
    summary = {
        "schema_version": 1,
        "views_manifest_sha256": digest(manifest),
        "whole_integrity": inventory(observations),
        "lu_site_severity": {
            "scope": "retrospective_single_study_same_protocol_reported_positive_CDR_Asn_sites",
            "source_url": f"https://doi.org/{LU_DOI}",
            "source_table": "Supplementary Table S2",
            "label": "stressed minus unstressed site deamidation (percentage points)",
            "condition": {"ph": 8.5, "temperature_c": 40, "duration_h": 168},
            "sites": len(sites),
            "antibodies": len(names),
            "ng_sites": sum(row["is_ng"] for row in sites),
            "excluded_deamidation_records": excluded,
            "study_count": 1,
            "grouping": (
                "Leave one antibody connected component out; edge for identity in "
                "either assayed variable domain with sufficient bidirectional coverage"
            ),
            "minimum_bidirectional_coverage_pct": MIN_COVERAGE,
            "constant_model": "training median",
            "motif_model": f"NG/other training median shrunk by {SHRINKAGE_SITES} sites to global",
            "all_sites_research_fit_pp": {
                "constant": constant,
                "NG": contextual[True],
                "other": contextual[False],
            },
            "metrics": metrics,
            "prediction_table": prediction_table,
            "limits": (
                "Only quantitatively reported positive sites enter this fit. No imputed "
                "negatives; no prediction of occurrence, intact-protein fraction, or "
                "functional retention. No independent-study or prospective validation."
            ),
        },
    }
    path = output / "integrity_summary.json"
    path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--views", type=Path, required=True)
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="Repository root")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(run(args.views, args.root, args.output))


if __name__ == "__main__":
    main()
