"""Register native endpoint semantics, source review, and disjoint A–E evidence views."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from build_dataset import canonical, digest
from verify_dataset import read_checked_table, require

WORK = Path(__file__).resolve().parents[2] / "outputs/alkali-mac-training"
COMPONENTS = {
    "P-shape": "P",
    "P-chain": "P",
    "P-assembly": "P",
    "C-global": "C",
    "C-site": "C",
    "F-binding": "F",
    "F-enzyme": "F",
    "F-other": "F",
    "E-auxiliary": "E",
}
RESIDUAL = "enzyme_residual_activity_after_alkali"
ALKALI_HEAT = "enzyme_residual_activity_after_alkali_heat"
TEMPERATURE_SHIFT = "reference_thermal_transition_shift_after_alkali"
FIBRILLATION = "insulin_fibrillation_lag_vs_formulation_control"
INSULIN_SPECIES = "insulin_other_related_substances_fraction"
DETERGENT = "enzyme_residual_activity_detergent_cold_control"
LU = "10.1080/19420862.2018.1548233"
FDA = "FDA-BLA-761072"

# Each observed task retains its unit and denominator as independent registry keys.
ENDPOINT_GROUPS = {
    "P-shape": (
        "far_uv_cd_after_alkali_exposure",
        "fluorescence_half_life",
        "reference_cd_spectral_shape_at_alkaline_ph",
        "reference_thermal_transition_at_alkaline_ph",
        TEMPERATURE_SHIFT,
    ),
    "P-chain": (
        "igg_area",
        "igg_nr_ce_sds_lmws_fraction",
        "igg_nr_cge_fragment_delta",
        "igg_nr_cge_intact_delta",
        "igg_r_ce_sds_lmws_fraction",
    ),
    "P-assembly": (
        "high_molecular_weight_area",
        "igg_sec_hmms_delta",
        "igg_sec_hmws_fraction",
        "igg_sec_lmms_delta",
        "igg_sec_monomer_delta",
        "igg_sec_monomer_fraction",
        FIBRILLATION,
        "lysate_soluble_tmt_relative_abundance_after_heat_ph",
        "monomer_area",
    ),
    "C-global": (
        "acidic_charge_variant_area",
        "disulfide_scission_first_order_rate",
        "igg_ice_acidic_delta",
        "igg_ice_basic_delta",
        "igg_ice_cpb_acidic_delta",
        "igg_ice_cpb_basic_delta",
        "igg_ice_cpb_main_delta",
        "igg_ice_main_delta",
        "igg_iec_acidic_fraction",
        "igg_iec_basic_fraction",
        "igg_iec_main_fraction",
        INSULIN_SPECIES,
    ),
    "C-site": (
        "igg_cdr_deamidated_fraction",
        "igg_chemical_delta_deamidation",
        "igg_chemical_delta_isomerization",
        "igg_chemical_delta_mass_unchanged_peptide_chromatographic_variant",
        "igg_fc_deamidated_fraction",
        "igg_peptide_deamidation_direction",
        "igg_site_absolute_deamidated_fraction",
        "ovalbumin_serine_epimerization_presence",
    ),
    "F-binding": (
        "binding_capacity_unspecified",
        "bli_binding_response",
        "column_dbc10",
        "column_dbc_retention",
        "elisa_ec50",
        "resin_eluate_fluorescence",
        "resin_performance_unspecified",
        "spr_binding_response",
        "spr_cycles_with_at_least_threshold_binding",
        "spr_equilibrium_kd",
        "spr_percent_active_after_alkali_denominator_unresolved",
        "static_igg_binding_capacity",
        "static_qmax",
    ),
    "F-enzyme": (
        "enzyme_ph_stability_qualitative",
        "enzyme_relative_activity_after_alkali_heat",
        "enzyme_relative_activity_challenge_max_normalized",
        "enzyme_relative_activity_denominator_unresolved",
        RESIDUAL,
        ALKALI_HEAT,
        DETERGENT,
    ),
    "F-other": (
        "igg_cell_potency_delta",
        "igg_cell_relative_potency",
        "reference_sweetness_threshold_after_alkali_heat",
    ),
    "E-auxiliary": (
        "enzyme_catalytic_ph_optimum",
        "enzyme_purified_expression_yield",
        "ephod_phenv",
    ),
}
ENDPOINT_FAMILY = {task: family for family, tasks in ENDPOINT_GROUPS.items() for task in tasks}
LOWER_FAVORABLE = {
    "elisa_ec50",
    "spr_equilibrium_kd",
    "reference_sweetness_threshold_after_alkali_heat",
    "high_molecular_weight_area",
    "igg_sec_hmms_delta",
    "igg_sec_hmws_fraction",
    "igg_nr_ce_sds_lmws_fraction",
    "igg_nr_cge_fragment_delta",
    "igg_r_ce_sds_lmws_fraction",
    "igg_cdr_deamidated_fraction",
    "igg_fc_deamidated_fraction",
    "igg_chemical_delta_deamidation",
    "igg_chemical_delta_isomerization",
    "igg_site_absolute_deamidated_fraction",
    INSULIN_SPECIES,
}
HIGHER_FAVORABLE = {
    "bli_binding_response",
    "column_dbc10",
    "column_dbc_retention",
    "spr_binding_response",
    "spr_cycles_with_at_least_threshold_binding",
    "static_igg_binding_capacity",
    "static_qmax",
    "igg_sec_monomer_delta",
    "igg_sec_monomer_fraction",
    "monomer_area",
    "igg_nr_cge_intact_delta",
    "igg_cell_potency_delta",
    "igg_cell_relative_potency",
    RESIDUAL,
    ALKALI_HEAT,
    DETERGENT,
    FIBRILLATION,
}
SCOPE_NOTES = {
    "P-shape": (
        "Native conformation readout or assay-specific proxy; no conversion to folded fraction."
    ),
    "P-chain": "Native chain/fragment readout; no inference about retention of conformation.",
    "P-assembly": "Native aggregation or assembly readout; no conversion to fraction of molecules.",
    "C-global": (
        "Native method-specific chemical or charge signal; "
        "no universal chemical integrity percentage."
    ),
    "C-site": "Site or reported peptide measurement; no whole-molecule integrity conversion.",
    "F-binding": (
        "Native binding signal, affinity or capacity; retain assay and reference separately."
    ),
    "F-enzyme": (
        "Native catalytic readout and comparison; preserve observed activation above 100 percent."
    ),
    "F-other": "Native nonbinding and noncatalytic functional assay; retain separate.",
    "E-auxiliary": "Auxiliary prior or target; no alkaline-exposure integrity or retention label.",
}
TASK_NOTES = {
    TEMPERATURE_SHIFT: (
        "Thermal-transition shift only; a proxy does not quantify conformation retention."
    ),
    FIBRILLATION: "Assay-specific fibrillation lag under agitation; no native monomer fraction.",
    INSULIN_SPECIES: (
        "HPLC other-related-substances fraction; interpretation limited to assay coverage."
    ),
    "disulfide_scission_first_order_rate": (
        "Disulfide chemistry, not demonstrated peptide-backbone cleavage."
    ),
    "igg_sec_lmms_delta": "SEC low-mass species; it does not directly localize backbone cleavage.",
    "igg_area": "Native CE-SDS IgG area fraction; area is not an absolute recovery measurement.",
    "lysate_soluble_tmt_relative_abundance_after_heat_ph": (
        "Lysate abundance signal; not purified native assembly."
    ),
    "elisa_ec50": (
        "Lower EC50 favors apparent binding; ratios with condition-specific WT stay separate."
    ),
    DETERGENT: "Detergent storage activity relative to same-duration refrigerated control.",
}
KEY_FIELDS = ("task_id", "domain", "unit", "baseline_definition", "study_id", "source_id")


def review_key(observation):
    return (
        observation["task_id"],
        observation["domain"],
        observation["unit"],
        observation.get("denominator") or "",
        observation["study_id"],
        observation["source_id"],
    )


def exact_review(task, domain, unit, baseline, study, source=None):
    return task, domain, unit, baseline, study, source or study


_ENZYME_REVIEWS = {
    RESIDUAL: (
        ("10.1007/s00253-023-12868-8", None),
        ("10.1007/s00253-023-12868-8", "WO2024246100A1"),
        ("10.1038/s41598-024-57819-z", None),
        ("10.1046/j.1432-1033.2002.03153.x", None),
        ("10.1093/protein/1.4.319", "US5700676"),
        ("10.1128/AEM.67.4.1744-1750.2001", None),
        ("10.1128/AEM.71.6.3285-3293.2005", None),
        ("10.1186/s12896-016-0310-9", None),
    ),
    ALKALI_HEAT: (
        ("10.1007/s13205-022-03339-4", None),
        ("10.5458/jag.54.77", None),
        ("WO2019036721A2", "US20210189363A1"),
    ),
}
STRICT_SOURCE_REVIEWS = frozenset(
    {
        exact_review(
            "column_dbc10",
            "affinity",
            "percent",
            "same_construct_pre_exposure",
            "CN202311630170",
            "EP4803541A1",
        ),
        exact_review(
            TEMPERATURE_SHIFT,
            "physical",
            "degC",
            "untreated_purified_a1_temperature_midpoint",
            "10.1074/jbc.M305926200",
        ),
        exact_review(
            FIBRILLATION,
            "physical",
            "fold",
            "mean_lag_of_zero_minute_control_formulation",
            "US20260216297A1",
        ),
        exact_review(
            INSULIN_SPECIES,
            "chemical",
            "percent",
            "reported_other_related_substances_percentage",
            "US20260216297A1",
        ),
        *(
            exact_review(task, "enzyme", "percent", "same_construct_untreated", study, source)
            for task, studies in _ENZYME_REVIEWS.items()
            for study, source in studies
        ),
    }
)

SOURCE_LEADS = (
    (
        FDA,
        "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2017/761072Orig1s000ChemR.pdf",
        "P-chain;P-assembly;C-site;F-other",
        "reference_only",
        "Product lots lack verified assayed chains.",
    ),
    (
        "Protein_A_2013",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC3776335/",
        "P-chain;F-binding",
        "source_review_required",
        "Review cleavage and binding. CD at pH 7.4 is a control.",
    ),
    (
        "HEWL_2014",
        "https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0087256",
        "P-assembly;F-enzyme",
        "source_review_required",
        "Separate labeled and unlabeled samples.",
    ),
    (
        LU,
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC6343770/",
        "C-site",
        "variable_domain_only",
        "Local VH/VL evidence, with source numbering and ambiguity retained.",
    ),
    (
        "BSA_2004",
        "https://pubmed.ncbi.nlm.nih.gov/15327362/",
        "P-shape;P-assembly",
        "source_review_required",
        "Verify conditions and primary measurements.",
    ),
    (
        "BSA_2008",
        "https://pubmed.ncbi.nlm.nih.gov/18463861/",
        "P-shape;P-assembly",
        "source_review_required",
        "Verify conditions and primary measurements.",
    ),
    (
        "Protein_A_2021",
        "https://pubmed.ncbi.nlm.nih.gov/33370685/",
        "C-site;F-binding",
        "source_review_required",
        "Verify assayed commercial resin chain identity.",
    ),
    (
        "PCDDB",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC5210608/",
        "P-shape;E-auxiliary",
        "discovery_entry",
        "Require actual alkaline conditions and exposure provenance.",
    ),
    (
        "ProtaBank",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC5980626/",
        "E-auxiliary",
        "discovery_entry",
        "Keep baseline properties distinct from post-exposure evidence.",
    ),
)


def strict_source_review(observation, reviews=STRICT_SOURCE_REVIEWS):
    """Check exact semantics on a source-reviewed row; callers still validate evidence and chain."""
    return review_key(observation) in reviews


def strict_eligibility_reason(observation, reviews=STRICT_SOURCE_REVIEWS):
    """A source approval cannot promote conflicts, weak labels, or reference sequences."""
    if observation["duplicate_of"]:
        return "known_duplicate"
    if observation["evidence_role"] != "direct":
        return "evidence_role_" + observation["evidence_role"]
    if observation["sequence_status"] not in {"verified_complete", "verified_reconstructed"}:
        return "assayed_chain_unverified"
    if observation["label_kind"] not in {"point", "interval", "left_censored", "right_censored"}:
        return "quantitative_label_required"
    if observation["candidate_status"] != "direct_full_sequence_candidate":
        return "direct_full_sequence_candidate_required"
    if not observation.get("denominator"):
        return "reference_definition_required"
    if not strict_source_review(observation, reviews):
        return "source_endpoint_unit_baseline_review_required"
    return ""


def load_additional_reviews(path):
    """Load intentionally reviewed new signatures without changing the frozen source defaults."""
    if path is None:
        return {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        mandatory = {*KEY_FIELDS, "review_status", "source_url", "review_basis"}
        require(
            mandatory <= set(reader.fieldnames or ()),
            "Additional source review columns are missing",
        )
        additional = {}
        for row in reader:
            if row["review_status"] != "strict_reviewed":
                continue
            key = tuple(row[field].strip() for field in KEY_FIELDS)
            require(
                all(key)
                and row["source_url"].startswith("https://")
                and row["review_basis"].strip(),
                f"Invalid strict source review on CSV line {reader.line_num}",
            )
            require(key[0] in ENDPOINT_FAMILY, f"Unregistered task on CSV line {reader.line_num}")
            require(
                key not in additional,
                f"Repeated strict source review on CSV line {reader.line_num}",
            )
            additional[key] = (row["source_url"], row["review_basis"])
    return additional


def endpoint_metadata(task):
    family = ENDPOINT_FAMILY.get(task, "unclassified")
    direction = "context_dependent"
    if task in LOWER_FAVORABLE:
        direction = "lower_favorable"
    elif task in HIGHER_FAVORABLE:
        direction = "higher_favorable"
    return {
        "component": COMPONENTS.get(family, "unclassified"),
        "subendpoint": family,
        "direction": direction,
        "scope_note": TASK_NOTES.get(task, SCOPE_NOTES.get(family, "Requires endpoint review.")),
    }


def measurement_context(observation):
    readout = json.loads(observation["readout_protocol_json"])
    exposure = json.loads(observation["exposure_metadata_json"])
    steps = json.loads(observation["protocol_steps_json"])
    step_types = {step.get("step", "").casefold() for step in steps}
    storage = readout.get("storage_after_neutralization_h")
    explicit = readout.get("measurement_state") or exposure.get("measurement_state")
    if explicit:
        state = explicit
    elif storage is not None:
        state = (
            "after_neutralization_no_storage"
            if storage == 0
            else "after_post_neutralization_storage"
        )
    elif "neutralization" in step_types:
        state = "after_neutralization_time_unspecified"
    elif any("post_alkali" in step and "exchange" in step for step in step_types):
        state = "after_buffer_exchange"
    elif observation["task_id"] in {
        "reference_cd_spectral_shape_at_alkaline_ph",
        "reference_thermal_transition_at_alkaline_ph",
    }:
        state = "at_alkaline_ph"
    elif observation["task_id"] in {RESIDUAL, ALKALI_HEAT, DETERGENT}:
        state = "post_exposure_retest_recovery_unspecified"
    else:
        state = "unknown"
    recovery = {
        "recorded_protocol_steps": steps,
        "recorded_readout_fields": {
            field: content
            for field, content in readout.items()
            if ("recovery" in field or "neutral" in field or "storage" in field)
            and content is not None
        },
    }
    return state, canonical(recovery)


def reviewed_local_site(observation, construct):
    if observation["source_id"] != LU or observation["sequence_status"] != "reference_only":
        return False
    positions = json.loads(observation["site_measurements_json"])
    chains = json.loads(construct["chains_json"])
    local_chain_roles = {
        row["chain_role"]
        for row in chains
        if json.loads(row["metadata_json"]).get("sequence_scope")
        == "published_sample_variable_domain_only"
    }
    roles = {"VH": "heavy_variable_domain", "VL": "light_variable_domain"}
    return len(positions) == 1 and all(
        site.get("scope") == "site"
        and site.get("assignment_ambiguous") is False
        and bool(site.get("reported_position"))
        and roles.get(site.get("chain_role")) in local_chain_roles
        for site in positions
    )


def evidence_use(observation, construct, metadata, reviews):
    if observation["duplicate_of"]:
        return "", "excluded_known_duplicate", "evidence_only"
    if observation["evidence_role"] == "conflict":
        return "", "conflicting_source_evidence", "evidence_only"
    strict_blocker = strict_eligibility_reason(observation, reviews)
    if observation["model_eligible"] == "true":
        require(not strict_blocker, f"{observation['observation_id']}: {strict_blocker}")
        return "A", "strict_reviewed", "native_endpoint_supervision"
    if not strict_blocker and review_key(observation) not in STRICT_SOURCE_REVIEWS:
        return "A", "strict_new_source_reviewed", "requires_grouped_split_review"
    if metadata["component"] == "E" and observation["evidence_role"] == "auxiliary":
        return "E", "auxiliary_only", "separate_auxiliary_task"
    if metadata["subendpoint"] == "C-site" and reviewed_local_site(observation, construct):
        return "C", "local_sequence_reviewed", "separate_local_site_task"
    if observation["label_kind"] == "qualitative":
        return "D", "qualitative_only", "weak_or_qualitative_inventory"
    if observation["sequence_status"] == "reference_only":
        denominator = (observation.get("denominator") or "").casefold()
        if not denominator or any(
            term in denominator for term in ("unknown", "unspecified", "unresolved", "conflicting")
        ):
            return "B", "reference_only_baseline_unresolved", "evidence_only"
        return "B", "reference_only", "reference_sensitivity_candidate"
    return "", "strict_source_or_assay_review_required", "evidence_only"


def row_views(observations, constructs, groups, reviews):
    for row in observations:
        meta = endpoint_metadata(row["task_id"])
        layer, status, usage = evidence_use(row, constructs[row["construct_id"]], meta, reviews)
        state, recovery = measurement_context(row)
        group = groups[row["observation_id"]]
        yield {
            **dict(zip(KEY_FIELDS, review_key(row), strict=True)),
            "observation_id": row["observation_id"],
            **meta,
            "evidence_layer": layer,
            "training_use": usage,
            "review_status": status,
            "measurement_state": state,
            "recovery_protocol_json": recovery,
            "evidence_role": row["evidence_role"],
            "sequence_status": row["sequence_status"],
            "label_kind": row["label_kind"],
            "value": row["value"],
            "lower": row["lower"],
            "upper": row["upper"],
            "measurement_json": row["measurement_json"],
            "readout_protocol_json": row["readout_protocol_json"],
            "source_url": row["source_url"],
            "source_locator": row["source_locator"],
            "rights_basis": row["rights_basis"],
            "construct_id": row["construct_id"],
            "exposure_id": row["exposure_id"],
            "readout_id": row["readout_id"],
            "family_id": row["family_id"],
            "parent_id": row["parent_id"],
            "evidence_group": group["evidence_group"],
            "exact_chain_group": group["exact_chain_group"],
            "joint_group_40": group["joint_group_40"],
            "model_eligible": row["model_eligible"],
            "eligibility_reason": row["eligibility_reason"],
        }


def summarize_sources(evidence, additional):
    by_source = defaultdict(list)
    for row in evidence:
        by_source[tuple(row[field] for field in KEY_FIELDS)].append(row)
    for key, rows in sorted(by_source.items()):
        layers = Counter(row["evidence_layer"] or "unassigned" for row in rows)
        statuses = Counter(row["review_status"] for row in rows)
        documented = key in STRICT_SOURCE_REVIEWS
        review_url, review_basis = additional.get(
            key,
            (rows[0]["source_url"], "Traceable frozen assay cohort") if documented else ("", ""),
        )
        yield {
            **dict(zip(KEY_FIELDS, key, strict=True)),
            "component": rows[0]["component"],
            "subendpoint": rows[0]["subendpoint"],
            "review_status": "strict_reviewed"
            if documented or key in additional
            else "no_strict_approval",
            "review_basis": review_basis,
            "source_url": review_url or rows[0]["source_url"],
            "rows": len(rows),
            "layers_json": canonical(dict(layers)),
            "row_reviews_json": canonical(dict(statuses)),
        }


def summarize_endpoints(evidence):
    by_endpoint = defaultdict(list)
    for row in evidence:
        by_endpoint[tuple(row[field] for field in KEY_FIELDS[:4])].append(row)
    for key, rows in sorted(by_endpoint.items()):
        layers = Counter(row["evidence_layer"] or "unassigned" for row in rows)
        strict = [row for row in rows if row["evidence_layer"] == "A"]
        yield {
            **dict(zip(KEY_FIELDS[:4], key, strict=True)),
            **endpoint_metadata(key[0]),
            "rows": len(rows),
            "strict_studies": len({row["study_id"] for row in strict}),
            "strict_groups": len(
                {row["joint_group_40"] for row in strict if row["joint_group_40"]}
            ),
            "layers_json": canonical(dict(layers)),
        }


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=tuple(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return {"rows": len(rows), "sha256": digest(path)}


def auxiliary_assets(work):
    assets = {}
    for kind, filename, unit in (
        ("pHopt", "auxiliary-data/phopt_manifest.json", "pH"),
        ("pHenv", "pretraining-data/phenv_manifest.json", "pH"),
    ):
        path = work / "ephod" / filename
        if not path.is_file():
            continue
        manifest = json.loads(path.read_text(encoding="utf-8"))
        assets[kind] = {
            "task_id": manifest["task_id"],
            "unit": unit,
            "evidence_layer": "E",
            "evidence_role": manifest["evidence_role"],
            "rows": manifest["rows"] if kind == "pHenv" else manifest["table"]["rows"],
            "manifest_path_relative_to_work": path.relative_to(work).as_posix(),
            "manifest_sha256": digest(path),
        }
    return assets


def build_registry(views, output, additional_reviews=None):
    manifest_path = views / "views_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    require(output.resolve() != views.resolve(), "Write the registry to a separate directory")
    tables = {
        name: read_checked_table(views / f"{name}.csv", manifest["tables"][f"{name}.csv"], (key,))
        for name, key in (
            ("observations", "observation_id"),
            ("constructs", "construct_id"),
            ("source_groups", "observation_id"),
        )
    }
    additional = load_additional_reviews(additional_reviews)
    reviews = STRICT_SOURCE_REVIEWS | additional.keys()
    evidence = list(
        row_views(
            tables["observations"],
            {row["construct_id"]: row for row in tables["constructs"]},
            {row["observation_id"]: row for row in tables["source_groups"]},
            reviews,
        )
    )
    counts = Counter(row["evidence_layer"] or "unassigned" for row in evidence)
    frozen_eligible = sum(
        row["evidence_layer"] == "A" and row["model_eligible"] == "true" for row in evidence
    )
    require(
        frozen_eligible == manifest["eligible_observations"],
        "Strict view differs from frozen eligibility",
    )
    outputs = {
        "endpoint_registry.csv": list(summarize_endpoints(evidence)),
        "source_review_registry.csv": list(summarize_sources(evidence, additional)),
        "evidence_views.csv": evidence,
        "source_discovery_leads.csv": [
            dict(
                zip(
                    (
                        "source_id",
                        "source_url",
                        "anticipated_subendpoints",
                        "status",
                        "review_basis",
                    ),
                    lead,
                    strict=True,
                )
            )
            for lead in SOURCE_LEADS
        ],
    }
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output, prefix=".evidence-registry-") as temporary:
        stage = Path(temporary)
        metadata = {name: write_csv(stage / name, rows) for name, rows in outputs.items()}
        report = {
            "schema_version": 1,
            "snapshot_manifest_sha256": manifest["snapshot_manifest_sha256"],
            "frozen_views_manifest_sha256": digest(manifest_path),
            "additional_source_review_sha256": digest(additional_reviews)
            if additional_reviews
            else None,
            "evidence_layer_rows": dict(sorted(counts.items())),
            "frozen_strict_rows": frozen_eligible,
            "strict_rows_requiring_new_folds": counts["A"] - frozen_eligible,
            "components": dict(sorted(Counter(row["component"] for row in evidence).items())),
            "registered_auxiliary_assets": auxiliary_assets(views.parent),
            "label_rule": (
                "One row per original observation. "
                "Compare only identical task, domain, unit and baseline. "
                "A labels with new source approvals require new grouped splits. "
                "B/C/D/E remain separate and require their own scopes."
            ),
            "tables": metadata,
        }
        filename = "manifest.json"
        (stage / filename).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        for name in (*metadata, filename):
            (stage / name).replace(output / name)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--views", type=Path, default=WORK / "views")
    parser.add_argument("--additional-reviews", type=Path)
    parser.add_argument(
        "--output", type=Path, default=WORK / "ephod-training/data/endpoint-registry"
    )
    args = parser.parse_args()
    report = build_registry(args.views, args.output, args.additional_reviews)
    print(f"{args.output}: {json.dumps(report['evidence_layer_rows'], sort_keys=True)}")


if __name__ == "__main__":
    main()
