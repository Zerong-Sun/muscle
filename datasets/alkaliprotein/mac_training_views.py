"""Freeze traceable model inputs and development folds from a verified local snapshot."""

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_homology import EDGE_COLUMNS, MIN_COVERAGE, align_pair, candidate_pairs
from audit_pfam import HIT_COLUMNS, LINK_COLUMNS, pfam_overlap
from audit_sequence_coverage import FULL_CHAIN, inventory
from build_dataset import EXPOSURE_FIELDS, canonical, digest, identifier
from build_report_views import write_table
from verify_dataset import require, verify

RESIDUAL = "enzyme_residual_activity_after_alkali"
JOINT_HEAT = "enzyme_residual_activity_after_alkali_heat"
PHYSICAL = "reference_thermal_transition_shift_after_alkali"
FIBRILLATION = "insulin_fibrillation_lag_vs_formulation_control"
INSULIN_SPECIES = "insulin_other_related_substances_fraction"
COHORTS = {
    RESIDUAL: {
        "10.1007/s00253-023-12868-8",
        "10.1038/s41598-024-57819-z",
        "10.1046/j.1432-1033.2002.03153.x",
        "10.1093/protein/1.4.319",
        "10.1128/AEM.67.4.1744-1750.2001",
        "10.1128/AEM.71.6.3285-3293.2005",
        "10.1186/s12896-016-0310-9",
    },
    JOINT_HEAT: {"10.1007/s13205-022-03339-4", "10.5458/jag.54.77", "WO2019036721A2"},
    "column_dbc10": {"CN202311630170"},
    PHYSICAL: {"10.1074/jbc.M305926200"},
    FIBRILLATION: {"US20260216297A1"},
    INSULIN_SPECIES: {"US20260216297A1"},
}
THRESHOLDS = (30, 40, 50, 80)
PRIMARY_THRESHOLD = 40
PATENT = re.compile(r"^[A-Z]{2}\d+[A-Z0-9]*$")
SPLIT_FIELDS = (
    "protocol",
    "identity_threshold_pct",
    "fold_id",
    "held_out",
    "assignment",
    "scorable",
    "independent_train_units",
    "group_id",
    "construct_id",
    "observation_id",
    "partition",
    "assessment_role",
)
FEATURE_FIELDS = (
    "feature_kind",
    "construct_id",
    "sequence_id",
    "sequence_sha256",
    "chain_id",
    "asset_id",
    "status",
    "source",
    "cache_path",
    "cache_sha256",
    "checkpoint",
    "checkpoint_sha256",
    "coverage_fraction",
    "window_count",
    "cache_index",
    "model_feature_eligible",
    "scope_json",
    "missing_reason",
)


def index(rows, key):
    return {row[key]: row for row in rows}


def by_key(rows, key):
    result = defaultdict(list)
    for row in rows:
        result[row[key]].append(row)
    return result


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def flag(value):
    return str(bool(value)).lower()


def endpoint(row):
    return row["task_id"], row["domain"], row["unit"]


def curated_eligibility(observation, construct):
    if observation["duplicate_of"]:
        return "duplicate_measurement"
    if observation["evidence_role"] != "direct":
        return "evidence_role_" + observation["evidence_role"]
    if observation["candidate_status"] != "direct_full_sequence_candidate":
        return "outside_direct_full_sequence_candidate"
    if construct["sequence_status"] not in FULL_CHAIN:
        return "assayed_chain_unverified"
    if observation["label_kind"] == "qualitative":
        return "qualitative_label"
    if not observation["denominator"]:
        return "missing_reference_definition"
    if observation["study_id"] not in COHORTS.get(observation["task_id"], set()):
        return "outside_reviewed_endpoint_cohort"
    return ""


def materialize_observations(tables):
    chains = by_key(tables["chains"], "construct_id")
    evidence = index(tables["splits"], "observation_id")
    exposures = index(tables["exposures"], "exposure_id")
    readouts = index(tables["readout_protocols"], "readout_id")
    steps = by_key(tables["protocol_steps"], "exposure_id")
    sites = by_key(tables["site_measurements"], "observation_id")
    constructs = {}
    for row in tables["constructs"]:
        key = row["construct_id"]
        chain_rows = sorted(chains[key], key=lambda chain: chain["chain_id"])
        copies_known = chain_rows and all(c["copy_number"] for c in chain_rows)
        constructs[key] = {
            **row,
            "chain_count": len(chain_rows),
            "total_chain_copies": sum(int(c["copy_number"]) for c in chain_rows)
            if copies_known
            else "",
            "chains_json": canonical(
                [
                    {**c, "sequence_id": c["sequence_sha256"], "length": len(c["sequence"])}
                    for c in chain_rows
                ]
            ),
        }

    observations = []
    for row in tables["observations"]:
        exposure = exposures[row["exposure_id"]]
        construct = constructs[row["construct_id"]]
        reason = curated_eligibility(row, construct)
        exposure_steps = [
            json.loads(s["step_json"])
            for s in sorted(steps[row["exposure_id"]], key=lambda s: int(s["step_number"]))
        ]
        site_rows = [
            json.loads(s["site_json"])
            for s in sorted(sites[row["observation_id"]], key=lambda s: int(s["site_number"]))
        ]
        observations.append(
            {
                **row,
                **{f"exposure_{field}": exposure[field] for field in EXPOSURE_FIELDS},
                "exposure_metadata_json": exposure["metadata_json"],
                "protocol_steps_json": canonical(exposure_steps),
                "readout_protocol_json": readouts[row["readout_id"]]["protocol_json"],
                "site_measurements_json": canonical(site_rows),
                "sequence_status": construct["sequence_status"],
                "model_eligible": flag(not reason),
                "eligibility_reason": reason,
            }
        )

    return list(constructs.values()), observations, evidence


def connected_groups(keys, links, prefix):
    parents = dict(zip(keys, keys, strict=True))

    def find(member):
        while parents[member] != member:
            parents[member] = parents[parents[member]]
            member = parents[member]
        return member

    for members in links:
        ordered = sorted(set(members))
        if ordered:
            anchor = ordered[0]
            for member in ordered[1:]:
                left, right = sorted((find(anchor), find(member)))
                parents[right] = left
    components = defaultdict(list)
    for key in keys:
        components[find(key)].append(key)
    return {
        key: identifier(prefix, sorted(members))
        for members in components.values()
        for key in members
    }


def make_group_edges(eligible, chains, evidence, pfam_dir):
    from Bio import __version__ as biopython_version

    keys = sorted({row["construct_id"] for row in eligible})
    chains = [row for row in chains if row["construct_id"] in keys]
    by_hash = defaultdict(set)
    for chain in chains:
        by_hash[chain["sequence_sha256"]].add(chain["construct_id"])
    exact_links = list(by_hash.values())
    exact_group = connected_groups(keys, exact_links, "exact")
    parents = [
        [row["construct_id"] for row in rows]
        for parent, rows in by_key(eligible, "parent_id").items()
        if parent
    ]
    studies = [
        [row["construct_id"] for row in rows] for rows in by_key(eligible, "study_id").values()
    ]
    families = [
        [row["construct_id"] for row in rows] for rows in by_key(eligible, "family_id").values()
    ]
    connected = defaultdict(set)
    for row in eligible:
        connected[evidence[row["observation_id"]]["evidence_group"]].add(row["construct_id"])

    # Exact-hash sets are supplied by the verified dataset. Align cross-set full chains
    # and separately join the domains detected by the local, pinned profile panel.
    edges = [hit for pair in candidate_pairs(chains, exact_group) if (hit := align_pair(pair))]
    hits, pfam_links, pfam_audit = pfam_overlap(chains, exact_group, pfam_dir, 2)
    exact_representative = {group: key for key, group in exact_group.items()}
    domain_edges = [
        [exact_representative[link["left_group"]], exact_representative[link["right_group"]]]
        for link in pfam_links
    ]
    groups = {}
    for threshold in THRESHOLDS:
        chain_edges = [
            [exact_representative[edge["left_group"]], exact_representative[edge["right_group"]]]
            for edge in edges
            if 100 * edge["identical_residues"] >= threshold * edge["paired_residues"]
        ]
        homology_edges = [*exact_links, *parents, *chain_edges, *domain_edges]
        groups[threshold] = {
            "homology": connected_groups(keys, homology_edges, "hom"),
            "study": connected_groups(keys, homology_edges + studies, "study"),
            "family": connected_groups(keys, homology_edges + families, "family"),
            "joint": connected_groups(
                keys,
                homology_edges + studies + families + list(connected.values()),
                "joint",
            ),
        }
    audit = {
        "thresholds_pct": THRESHOLDS,
        "primary_threshold_pct": PRIMARY_THRESHOLD,
        "mutual_min_chain_coverage_pct": MIN_COVERAGE,
        "global_alignment": "BLOSUM62; gap open -10; gap extend -0.5; identity per paired residue",
        "biopython_version": biopython_version,
        "distinct_eligible_constructs": len(keys),
        "distinct_eligible_chain_sequences": len(by_hash),
        "retained_cross_group_chain_edges": len(edges),
        "targeted_pfam": pfam_audit,
        "eligible_graph_scope": (
            "Only reviewed eligible constructs are aligned. Joint also links through verified "
            "snapshot evidence components spanning study, family, parent and exact chain."
        ),
    }
    return exact_group, groups, edges, hits, pfam_links, audit


def grouped_split(protocol, threshold, universe, tested, groups, held_out, unit):
    test_ids = {row["observation_id"] for row in tested}
    test_groups = {groups[row["construct_id"]] for row in tested}
    fold_id = identifier("fold", [protocol, threshold, held_out])
    assigned = {}
    train_groups = defaultdict(set)
    train_studies = defaultdict(set)
    for row in universe:
        oid = row["observation_id"]
        group_id = groups[row["construct_id"]]
        if oid in test_ids:
            assignment = "test"
        elif group_id in test_groups:
            assignment = "excluded_linked_evidence"
        else:
            assignment = "train"
            train_groups[endpoint(row)].add(group_id)
            train_studies[endpoint(row)].add(row["study_id"])
        assigned[oid] = assignment, group_id

    require(
        all(
            group not in test_groups
            for assignment, group in assigned.values()
            if assignment == "train"
        ),
        f"{fold_id}: group leakage",
    )
    require(
        not (
            {
                row["construct_id"]
                for row in universe
                if assigned[row["observation_id"]][0] == "train"
            }
            & {row["construct_id"] for row in tested}
        ),
        f"{fold_id}: construct crosses partitions",
    )
    return [
        dict(
            zip(
                SPLIT_FIELDS,
                (
                    protocol,
                    threshold,
                    fold_id,
                    held_out,
                    assigned[oid][0],
                    flag(
                        len(train_groups[endpoint(row)]) >= 2
                        and (unit == "exact_construct" or len(train_studies[endpoint(row)]) >= 2)
                    ),
                    len(train_groups[endpoint(row)]),
                    assigned[oid][1],
                    row["construct_id"],
                    oid,
                    "development",
                    "retrospective_development",
                ),
                strict=True,
            )
        )
        for row in universe
        if (oid := row["observation_id"])
    ]


def materialize_splits(observations, evidence, exact_groups, groups):
    eligible = [row for row in observations if row["model_eligible"] == "true"]
    splits = [
        dict(
            zip(
                SPLIT_FIELDS,
                (
                    "snapshot_partition",
                    "",
                    "",
                    "",
                    "development",
                    "false",
                    0,
                    evidence[row["observation_id"]]["evidence_group"],
                    row["construct_id"],
                    row["observation_id"],
                    evidence[row["observation_id"]]["partition"],
                    "evidence_inventory",
                ),
                strict=True,
            )
        )
        for row in observations
    ]
    for threshold, graph in groups.items():
        for protocol, stratify, group_name in (
            ("leave_study_out", "study_id", "study"),
            ("leave_family_out", "family_id", "family"),
            ("leave_homology_cluster_out", None, "homology"),
            ("joint_strict", None, "joint"),
        ):
            group_map = graph[group_name]
            tests = defaultdict(list)
            for row in eligible:
                held_out = row[stratify] if stratify else group_map[row["construct_id"]]
                tests[held_out].append(row)
            for held_out, test in sorted(tests.items()):
                splits.extend(
                    grouped_split(protocol, threshold, eligible, test, group_map, held_out, "study")
                )
    for family, universe in sorted(by_key(eligible, "family_id").items()):
        tests = defaultdict(list)
        for row in universe:
            tests[exact_groups[row["construct_id"]]].append(row)
        if len(tests) < 3:
            continue
        for held_out, test in sorted(tests.items()):
            splits.extend(
                grouped_split(
                    "same_family_new_variant",
                    "",
                    universe,
                    test,
                    exact_groups,
                    f"{family}/{held_out}",
                    "exact_construct",
                )
            )
    return splits


def source_groups(observations, evidence, exact_groups, groups):
    rows = []
    for row in observations:
        partition = evidence[row["observation_id"]]
        study = row["study_id"]
        construct = row["construct_id"]
        rows.append(
            {
                "observation_id": row["observation_id"],
                "construct_id": construct,
                "source_id": row["source_id"],
                "study_id": study,
                "patent_family_id": study if PATENT.fullmatch(study) else "",
                "patent_document_id": row["source_id"]
                if PATENT.fullmatch(row["source_id"])
                else "",
                "experiment_series_id": row["batch_id"],
                "family_id": row["family_id"],
                "parent_id": row["parent_id"],
                "duplicate_of": row["duplicate_of"],
                "exact_construct_group": partition["exact_construct_group"],
                "evidence_group": partition["evidence_group"],
                "exact_chain_group": exact_groups.get(construct, ""),
                **{
                    f"homology_group_{pct}": graph["homology"].get(construct, "")
                    for pct, graph in groups.items()
                },
                **{
                    f"joint_group_{pct}": graph["joint"].get(construct, "")
                    for pct, graph in groups.items()
                },
            }
        )
    return rows


def endpoint_dictionary(tasks, observations):
    observed = defaultdict(list)
    for row in observations:
        observed[endpoint(row)].append(row)
    results = []
    for task in tasks:
        linked = observed[endpoint(task)]
        cohort = [row for row in linked if row["model_eligible"] == "true"]
        studies = {row["study_id"] for row in cohort}
        results.append(
            {
                **task,
                "source_observations": len(linked),
                "eligible_observations": len(cohort),
                "eligible_studies": len(studies),
                "eligible_constructs": len({row["construct_id"] for row in cohort}),
                "label_kind_counts_json": canonical(Counter(row["label_kind"] for row in linked)),
                "reference_definitions_json": canonical(
                    sorted({row["denominator"] for row in linked})
                ),
                "model_scale": "native_percent_pp"
                if cohort and task["unit"] == "percent"
                else task["unit"],
                "fit_rule": "separate_endpoint; interval_or_censored_bounds"
                if cohort
                else "evidence_only",
            }
        )
    return results


def embedding_assets(metadata_paths):
    assets = {}
    for metadata_path in metadata_paths:
        meta = json.loads(metadata_path.read_text(encoding="utf-8"))
        model = meta["model"]
        require(model not in assets, f"Two embedding caches for ESM-2 {model}")
        npz = metadata_path.with_suffix("")
        coverage_path = npz.with_suffix(".coverage.csv")
        require(digest(npz) == meta["npz_sha256"], f"{npz}: invalid checksum")
        require(
            digest(coverage_path) == meta["coverage_sha256"], f"{coverage_path}: invalid checksum"
        )
        coverage = read_csv(coverage_path)
        listed = index(coverage, "sequence_sha256")
        require(len(listed) == len(coverage), f"{coverage_path}: duplicate sequence hash")
        available = [row for row in coverage if row["status"] == "available"]
        expected_rows = list(range(meta["shape"][0]))
        require(
            sorted(int(row["feature_index"]) for row in available) == expected_rows,
            f"{coverage_path}: invalid embedding indices",
        )
        import numpy as np

        with np.load(npz, allow_pickle=False) as store:
            hashes = store["sequence_sha256"]
            values = store["embeddings"]
            require(
                values.dtype.name == "float32" and list(values.shape) == meta["shape"],
                f"{npz}: invalid embedding dtype or shape",
            )
            require(
                values.shape[0] == len(hashes) and np.isfinite(values).all(),
                f"{npz}: invalid vector values",
            )
            require(
                all(
                    hashes[int(row["feature_index"])] == row["sequence_sha256"] for row in available
                ),
                f"{npz}: coverage sequence differs",
            )
        assets[model] = meta, npz, listed
    return assets


def feature_row(**values):
    return dict.fromkeys(FEATURE_FIELDS, "") | values


def sequence_features(tables, eligible_constructs, asset_paths, output):
    from os.path import relpath

    chains = [row for row in tables["chains"] if row["construct_id"] in eligible_constructs]
    assets = embedding_assets(asset_paths)
    rows = []
    for model in ("150m", "35m"):
        meta, npz, coverage = assets.get(model, ({}, None, {}))
        checkpoint = f"{meta['repo_id']}@{meta['revision']}" if meta else f"esm2_{model}"
        checkpoint_hash = meta.get("weights_sha256", "")
        cache_path = relpath(npz, output) if npz is not None else ""
        cache_hash = meta.get("npz_sha256", "")
        for sha, chain_rows in sorted(by_key(chains, "sequence_sha256").items()):
            hit = coverage.get(sha, {})
            status = hit.get("status", "missing")
            available = status == "available"
            scope = {
                "chain_ids": sorted({row["chain_id"] for row in chain_rows}),
                "construct_ids": sorted({row["construct_id"] for row in chain_rows}),
                "sequence_length": len(chain_rows[0]["sequence"]),
                "pooling": meta.get("pooling"),
                "long_chain_protocol": meta.get("long_chain_protocol"),
                "device": meta.get("device"),
            }
            rows.append(
                feature_row(
                    feature_kind="sequence_embedding",
                    sequence_id=sha,
                    sequence_sha256=sha,
                    asset_id=f"esm2_{model}",
                    status=status,
                    source="frozen_esm2",
                    cache_path=cache_path,
                    cache_sha256=cache_hash,
                    checkpoint=checkpoint,
                    checkpoint_sha256=checkpoint_hash,
                    coverage_fraction=1.0 if available else 0.0,
                    window_count=hit.get("window_count", ""),
                    cache_index=hit.get("feature_index", ""),
                    model_feature_eligible=flag(available),
                    scope_json=canonical(scope),
                    missing_reason="" if available else (hit.get("reason") or "cache_not_built"),
                )
            )
        for construct, chain_rows in sorted(by_key(chains, "construct_id").items()):
            available = sum(
                coverage.get(row["sequence_sha256"], {}).get("status") == "available"
                for row in chain_rows
            )
            complete = available == len(chain_rows)
            rows.append(
                feature_row(
                    feature_kind="construct_sequence_coverage",
                    construct_id=construct,
                    asset_id=f"esm2_{model}",
                    status="available" if complete else "missing",
                    source="all_assayed_chains",
                    cache_path=cache_path,
                    cache_sha256=cache_hash,
                    checkpoint=checkpoint,
                    checkpoint_sha256=checkpoint_hash,
                    coverage_fraction=available / len(chain_rows),
                    model_feature_eligible=flag(complete),
                    scope_json=canonical(
                        {"available_chains": available, "total_chains": len(chain_rows)}
                    ),
                    missing_reason="" if complete else "requires_all_assayed_chains",
                )
            )
    return rows


def structure_features(tables, observations, eligible_constructs, bundle_path, output):
    from os.path import relpath

    structure_rows = []
    seen = set()
    if bundle_path is not None:
        bundle = json.loads((bundle_path / "bundle_manifest.json").read_text(encoding="utf-8"))
        for name, entry in bundle["files"].items():
            require(digest(bundle_path / name) == entry["sha256"], f"{name}: structure checksum")
        coordinates = index(read_csv(bundle_path / "structures.csv"), "pdb_id")
        obs_by_id = index(observations, "observation_id")
        chain_by_id = index(tables["chains"], "chain_id")
        for link in read_csv(bundle_path / "structure_chain_mapping.csv"):
            observation = obs_by_id.get(link["observation_id"])
            chain = chain_by_id.get(link["assayed_chain_id"])
            if not observation or not chain:
                continue
            construct = observation["construct_id"]
            require(
                construct == chain["construct_id"] == link["construct_id"],
                "Structure maps to different construct",
            )
            require(
                chain["sequence_sha256"] == link["assayed_chain_sha256"],
                "Structure mapping has different sequence hash",
            )
            entry = coordinates[link["pdb_id"]]
            relation = link["structure_assay_linkage"]
            pre_stress_reference = relation in {
                "independent_crystal_reference",
                "same_study_crystal_reference",
            }
            usable = (
                pre_stress_reference
                and construct in eligible_constructs
                and link["canonical_sequence_match"] == "exact_full_length"
            )
            if usable:
                seen.add(construct)
            structure_rows.append(
                feature_row(
                    feature_kind="structure_chain_mapping",
                    construct_id=construct,
                    sequence_id=chain["sequence_sha256"],
                    sequence_sha256=chain["sequence_sha256"],
                    chain_id=chain["chain_id"],
                    asset_id=entry["pdb_id"],
                    status="available_reference" if pre_stress_reference else "evidence_only",
                    source="experimental_exact",
                    cache_path=relpath(bundle_path / entry["mmcif_path"], output),
                    cache_sha256=entry["sha256"],
                    checkpoint=entry["pdb_version"],
                    coverage_fraction=link["coordinate_coverage_fraction"],
                    model_feature_eligible=flag(usable),
                    scope_json=canonical(
                        {
                            "observation_id": link["observation_id"],
                            "structure_assay_linkage": relation,
                            "auth_asym_id": link["auth_asym_id"],
                            "label_asym_id": link["label_asym_id"],
                            "model_number": link["model_number"],
                            "mapping": link["canonical_sequence_match"],
                        }
                    ),
                    missing_reason="" if pre_stress_reference else "post_exposure_evidence",
                )
            )

    structure_rows.extend(
        feature_row(
            feature_kind="construct_structure_coverage",
            construct_id=construct,
            status="mapped_chain_reference" if construct in seen else "missing",
            source="local_structure_bundle",
            model_feature_eligible="false",
            missing_reason="descriptor_and_assembly_validation_pending"
            if construct in seen
            else "no_eligible_local_reference",
        )
        for construct in sorted(eligible_constructs)
    )
    return structure_rows


def build(snapshot, output, pfam_dir, structure_bundle=None, embedding_metadata=()):
    tables = verify(snapshot)
    snapshot_digest = digest(snapshot / "manifest.json")
    constructs, observations, evidence = materialize_observations(tables)
    eligible = [row for row in observations if row["model_eligible"] == "true"]
    require(eligible, "No observations meet the reviewed endpoint cohort rules")
    eligible_constructs = {row["construct_id"] for row in eligible}
    exact, groups, edges, hits, pfam_links, audit = make_group_edges(
        eligible,
        tables["chains"],
        evidence,
        pfam_dir,
    )
    splits = materialize_splits(observations, evidence, exact, groups)
    group_rows = source_groups(observations, evidence, exact, groups)
    endpoints = endpoint_dictionary(tables["tasks"], observations)
    features = sequence_features(tables, eligible_constructs, embedding_metadata, output)
    features.extend(
        structure_features(tables, observations, eligible_constructs, structure_bundle, output)
    )

    fold_audit = {}
    for protocol, rows in sorted(by_key(splits, "protocol").items()):
        if protocol == "snapshot_partition":
            continue
        fold_audit[protocol] = {
            "folds": len({row["fold_id"] for row in rows}),
            "folds_with_scorable_test": len(
                {
                    row["fold_id"]
                    for row in rows
                    if row["assignment"] == "test" and row["scorable"] == "true"
                }
            ),
            "primary_or_variant_folds": len(
                {
                    row["fold_id"]
                    for row in rows
                    if row["identity_threshold_pct"] in (PRIMARY_THRESHOLD, "")
                }
            ),
        }
    audit["folds"] = fold_audit
    audit["shared_construct_or_active_group_crossovers"] = 0
    audit["scorable_rule"] = (
        "Two assigned training components and two training studies per endpoint. "
        "Same-family variant holdout uses two exact-chain components within the known family."
    )

    definitions = {
        "constructs.csv": (tuple(constructs[0]), constructs),
        "observations.csv": (tuple(observations[0]), observations),
        "source_groups.csv": (tuple(group_rows[0]), group_rows),
        "split_manifest.csv": (SPLIT_FIELDS, splits),
        "feature_manifest.csv": (FEATURE_FIELDS, features),
        "endpoint_dictionary.csv": (tuple(endpoints[0]), endpoints),
        "homology_edges.csv": (EDGE_COLUMNS, edges),
        "pfam_hits.csv": (HIT_COLUMNS, hits),
        "pfam_domain_links.csv": (LINK_COLUMNS, pfam_links),
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temporary:
        stage = Path(temporary)
        metadata = {
            filename: write_table(stage, filename, fields, rows)
            for filename, (fields, rows) in definitions.items()
        }
        inventory(snapshot, stage)
        sequence_artifacts = {}
        for filename in (
            "observations_sequence_evidence.csv",
            "sequence_coverage_by_source.csv",
            "sequence_coverage_summary.json",
        ):
            sequence_artifacts[filename] = {"sha256": digest(stage / filename)}
        manifest = {
            "schema_version": "1.0.0",
            "snapshot_directory": snapshot.name,
            "snapshot_manifest_sha256": snapshot_digest,
            "tables": metadata,
            "sequence_audit": sequence_artifacts,
            "split_audit": audit,
            "observations": len(observations),
            "eligible_observations": len(eligible),
            "eligible_constructs": len(eligible_constructs),
            "eligible_by_endpoint": dict(Counter(row["task_id"] for row in eligible)),
            "blocked_observations_by_reason": dict(
                Counter(
                    row["eligibility_reason"] for row in observations if row["eligibility_reason"]
                )
            ),
            "prospective_blind_labels": 0,
            "local_use": (
                "Local source snapshot includes records whose redistribution is unresolved."
            ),
            "fit_rule": (
                "Use only model_eligible rows and their exact split and endpoint. "
                "Source identities serve aggregation and auditing. "
                "Test assignments are retrospective development folds."
            ),
            "condition_rule": (
                "Exposure fields, recovery protocol steps and assay protocol retain provenance. "
                "Alkali molarity and pH remain distinct measurements. Value and bounds stay in "
                "their source units with the original reference definition."
            ),
        }
        staged_manifest = stage / "views_manifest.json"
        staged_manifest.write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        previous = output / staged_manifest.name
        if previous.exists():
            lock = json.loads(previous.read_text(encoding="utf-8"))
            for filename in definitions.keys() - {"feature_manifest.csv"}:
                require(
                    lock["snapshot_manifest_sha256"] == snapshot_digest
                    and lock["tables"][filename] == metadata[filename],
                    f"{filename}: frozen view changed. Choose a new output directory",
                )
        output.mkdir(parents=True, exist_ok=True)
        for filename in sorted(stage.iterdir()):
            if filename != staged_manifest:
                filename.replace(output / filename.name)
        staged_manifest.replace(output / staged_manifest.name)
    print(
        f"{len(eligible)}/{len(observations)} eligible observations; "
        f"{len(eligible_constructs)} constructs; {len(splits)} split records"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--pfam-dir", type=Path, required=True)
    parser.add_argument("--structure-bundle", type=Path)
    parser.add_argument("--embedding-metadata", type=Path, action="append", default=[])
    args = parser.parse_args()
    build(args.snapshot, args.output, args.pfam_dir, args.structure_bundle, args.embedding_metadata)
