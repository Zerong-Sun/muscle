"""Build the normalized local evidence registry and the redistribution-reviewed export."""

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import file_digest, sha256
import json
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from urllib.parse import urlparse

from build_affinity import iter_affinity
from build_enzymes import iter_enzymes

HERE = Path(__file__).resolve().parent
SCHEMA_VERSION = "0.1.0"
TABLES = {
    "constructs": (
        "construct_id construct_name sequence_status metadata_json"
    ),
    "chains": (
        "chain_id construct_id sequence sequence_sha256 chain_role copy_number metadata_json"
    ),
    "exposures": (
        "exposure_id ph alkali alkali_molar temperature_c duration_h cycles metadata_json"
    ),
    "protocol_steps": "exposure_id step_number step_json",
    "readout_protocols": "readout_id protocol_json",
    "observations": (
        "observation_id construct_id exposure_id readout_id source_id source_url local_id "
        "source_locator study_id family_id parent_id batch_id domain task_id unit "
        "label_kind value lower upper denominator pre post measurement_json "
        "evidence_role candidate_status notes duplicate_of input_path redistribution terms_url rights_basis"
    ),
    "site_measurements": "observation_id site_number site_json",
    "sources": "source_id source_urls_json",
    "tasks": "task_id domain unit",
    "splits": "observation_id exact_construct_group evidence_group partition",
    "coverage": "task_id evidence_role rows constructs studies families evidence_groups",
    "development_folds": "fold_id protocol held_out observation_id assignment scorable",
}
LABEL_FIELDS = {
    "point": {"value"},
    "interval": {"lower", "upper"},
    "left_censored": {"upper"},
    "right_censored": {"lower"},
    "qualitative": set(),
}
SEQUENCE_STATUSES = {"verified_complete", "verified_reconstructed", "reference_only", "unknown"}
DIRECT_SEQUENCES = {"verified_complete", "verified_reconstructed"}
ROLES = {"direct", "auxiliary", "candidate", "conflict"}
AMINO_ACIDS = re.compile(r"[ACDEFGHIKLMNPQRSTVWYBXZJUO]+", re.ASCII)
EXPOSURE_FIELDS = ("ph", "alkali", "alkali_molar", "temperature_c", "duration_h", "cycles")


def canonical(obj):
    return json.dumps(obj, ensure_ascii=False, allow_nan=False, sort_keys=True, separators=(",", ":"))


def identifier(prefix, obj):
    return f"{prefix}-{sha256(canonical(obj).encode()).hexdigest()[:24]}"


def digest(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def metadata(obj, columns):
    return canonical({key: value for key, value in obj.items() if key not in columns})


def check_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def validate_row(row):
    row_id = (row["source_id"], row["local_id"])
    for key in ("source_id", "local_id", "study_id", "family_id", "source_locator",
                "task_id", "domain", "unit", "input_path"):
        if not row.get(key):
            raise ValueError(f"{row_id}: missing {key}")
    if urlparse(row["source_url"]).scheme not in {"https", "http"}:
        raise ValueError(f"{row_id}: missing traceable source URL")
    if row["redistribution"] not in {"reviewed", "unresolved"}:
        raise ValueError(f"{row_id}: unknown redistribution status")
    if row["redistribution"] == "reviewed" and not row.get("rights_basis"):
        raise ValueError(f"{row_id}: redistribution review lacks its basis")
    if row["sequence_status"] not in SEQUENCE_STATUSES or row["evidence_role"] not in ROLES:
        raise ValueError(f"{row_id}: invalid evidence or sequence status")
    if row["sequence_status"] in DIRECT_SEQUENCES and not row["chains"]:
        raise ValueError(f"{row_id}: verified construct has no sequence")
    if not row["chains"] and not row.get("construct_name"):
        raise ValueError(f"{row_id}: missing construct name")
    for chain in row["chains"]:
        if not AMINO_ACIDS.fullmatch(chain["sequence"]):
            raise ValueError(f"{row_id}: invalid chain alphabet")
        copies = chain.get("copy_number")
        if copies is not None and (type(copies) is not int or copies < 1):
            raise ValueError(f"{row_id}: invalid stoichiometry")
    measurement = row["measurement"]
    supplied = {key for key in ("value", "lower", "upper") if measurement.get(key) is not None}
    if supplied != LABEL_FIELDS[row["label_kind"]] or any(
        not check_number(measurement[key]) for key in supplied
    ):
        raise ValueError(f"{row_id}: inconsistent label fields")
    if row["label_kind"] == "interval" and measurement["lower"] > measurement["upper"]:
        raise ValueError(f"{row_id}: inverted interval")
    for key in ("ph", "alkali_molar", "temperature_c", "duration_h", "cycles"):
        value = row["exposure"].get(key)
        if value is not None and not check_number(value):
            raise ValueError(f"{row_id}: exposure {key} is not numeric")


def store(table, key, value):
    if key in table and table[key] != value:
        raise ValueError(f"conflicting attributes for {key}")
    table[key] = value


def construct_records(row):
    chains = sorted(row["chains"], key=canonical)
    status = row["sequence_status"]
    meta = row.get("construct_metadata", {})
    name = row.get("construct_name")
    identity = (
        [chains, status, meta]
        if status in DIRECT_SEQUENCES
        else [row["study_id"], name, chains, status, meta]
    )
    construct_id = identifier("ct", identity)
    construct = {
        "construct_id": construct_id,
        "construct_name": name,
        "sequence_status": status,
        "metadata_json": canonical(meta),
    }
    chain_records = []
    for index, chain in enumerate(chains, 1):
        chain_records.append({
            "chain_id": f"{construct_id}:{index}",
            "construct_id": construct_id,
            "sequence": chain["sequence"],
            "sequence_sha256": sha256(chain["sequence"].encode()).hexdigest(),
            "chain_role": chain.get("chain_role"),
            "copy_number": chain.get("copy_number"),
            "metadata_json": metadata(chain, {"sequence", "chain_role", "copy_number"}),
        })
    return construct, chain_records


def link_groups(observations, chains):
    """Connect known families, studies, parents and shared exact chains across endpoints."""
    sequence_hashes = defaultdict(set)
    for chain in chains:
        sequence_hashes[chain["construct_id"]].add(chain["sequence_sha256"])
    neighbors = defaultdict(set)
    for row in observations:
        keys = [
            ("construct", row["construct_id"]),
            ("family", row["family_id"]),
            ("study", row["study_id"]),
            *(("chain", key) for key in sequence_hashes[row["construct_id"]]),
        ]
        if row["parent_id"]:
            keys.append(("parent", row["parent_id"]))
        for key in keys:
            neighbors[key].add(row["observation_id"])
    component = {row["observation_id"]: row["observation_id"] for row in observations}

    def representative(item):
        while component[item] != item:
            component[item] = component[component[item]]
            item = component[item]
        return item

    for linked in neighbors.values():
        anchor = min(linked)
        for member in linked:
            component[representative(member)] = representative(anchor)
    members = defaultdict(list)
    for item in component:
        members[representative(item)].append(item)
    groups = {}
    for items in members.values():
        group_id = identifier("eg", sorted(items))
        groups.update(dict.fromkeys(items, group_id))
    split_rows = []
    for row in observations:
        hashes = sorted(sequence_hashes[row["construct_id"]])
        split_rows.append({
            "observation_id": row["observation_id"],
            "exact_construct_group": identifier("sq", hashes) if hashes else None,
            "evidence_group": groups[row["observation_id"]],
            "partition": "development",
        })
    return split_rows


def development_folds(observations, splits):
    candidates = [
        row for row in observations if row["candidate_status"] == "direct_full_sequence_candidate"
    ]
    for protocol, held_column in (("leave_study_out", "study_id"), ("leave_family_out", "family_id")):
        for held_out in sorted({row[held_column] for row in candidates}):
            fold_id = identifier("fold", [protocol, held_out])
            test_rows = [row for row in candidates if row[held_column] == held_out]
            test_ids = {row["observation_id"] for row in test_rows}
            excluded_groups = {splits[row_id]["evidence_group"] for row_id in test_ids}
            train_studies = defaultdict(set)
            train_ids = set()
            for row in candidates:
                row_id = row["observation_id"]
                if splits[row_id]["evidence_group"] not in excluded_groups:
                    train_ids.add(row_id)
                    key = (row["task_id"], row["unit"], row["domain"])
                    train_studies[key].add(row["study_id"])
            for row in candidates:
                row_id = row["observation_id"]
                key = (row["task_id"], row["unit"], row["domain"])
                if row_id in test_ids:
                    assignment = "test"
                elif row_id in train_ids:
                    assignment = "train"
                else:
                    assignment = "excluded_linked_evidence"
                yield {
                    "fold_id": fold_id,
                    "protocol": protocol,
                    "held_out": held_out,
                    "observation_id": row_id,
                    "assignment": assignment,
                    "scorable": str(len(train_studies[key]) >= 2).lower(),
                }


def normalize(rows):
    tables = {name: {} for name in TABLES}
    source_urls = defaultdict(set)
    for row in rows:
        validate_row(row)
        observation_id = identifier("ob", [row["source_id"], row["local_id"]])
        if observation_id in tables["observations"]:
            raise ValueError(f"duplicate measurement ID: {row['source_id']}/{row['local_id']}")
        construct, chains = construct_records(row)
        construct_id = construct["construct_id"]
        current = tables["constructs"].get(construct_id)
        # Pick a stable display name for exact constructs published under multiple aliases.
        if current:
            names = [name for name in (current["construct_name"], construct["construct_name"]) if name]
            construct["construct_name"] = min(names, default=None)
        tables["constructs"][construct_id] = construct
        for chain in chains:
            store(tables["chains"], chain["chain_id"], chain)
        exposure = row["exposure"]
        steps = row.get("protocol_steps", [])
        exposure_id = identifier("ex", [exposure, steps])
        store(tables["exposures"], exposure_id, {
            "exposure_id": exposure_id,
            **{key: exposure.get(key) for key in EXPOSURE_FIELDS},
            "metadata_json": metadata(exposure, EXPOSURE_FIELDS),
        })
        for index, step in enumerate(steps, 1):
            store(tables["protocol_steps"], (exposure_id, index), {
                "exposure_id": exposure_id, "step_number": index, "step_json": canonical(step),
            })
        readout_id = identifier("rd", row["readout"])
        store(tables["readout_protocols"], readout_id, {
            "readout_id": readout_id, "protocol_json": canonical(row["readout"]),
        })
        source_urls[row["source_id"]].add(row["source_url"])
        measurement = row["measurement"]
        measurement_fields = ("value", "lower", "upper", "denominator", "pre", "post")
        observation = {key: row.get(key) for key in TABLES["observations"].split()}
        observation.update({
            "observation_id": observation_id,
            "construct_id": construct_id,
            "exposure_id": exposure_id,
            "readout_id": readout_id,
            **{key: measurement.get(key) for key in measurement_fields},
            "measurement_json": metadata(measurement, measurement_fields),
            "candidate_status": (
                "direct_full_sequence_candidate"
                if row["evidence_role"] == "direct" and row["sequence_status"] in DIRECT_SEQUENCES
                and row["label_kind"] != "qualitative" and not row.get("duplicate_of")
                else "evidence_only"
            ),
        })
        tables["observations"][observation_id] = observation
        # A task may have multiple source units, which get separate entries in the dictionary.
        task_columns = TABLES["tasks"].split()
        task = {key: row[key] for key in task_columns}
        store(tables["tasks"], tuple(task.values()), task)
        for index, site in enumerate(row.get("site_measurements", []), 1):
            tables["site_measurements"][observation_id, index] = {
                "observation_id": observation_id, "site_number": index, "site_json": canonical(site),
            }

    for source_id, urls in source_urls.items():
        tables["sources"][source_id] = {"source_id": source_id, "source_urls_json": canonical(sorted(urls))}
    observations = list(tables["observations"].values())
    for row in link_groups(observations, tables["chains"].values()):
        tables["splits"][row["observation_id"]] = row
    for row in development_folds(observations, tables["splits"]):
        tables["development_folds"][row["fold_id"], row["observation_id"]] = row
    by_task = defaultdict(list)
    for row in observations:
        by_task[row["task_id"], row["evidence_role"]].append(row)
    for (task, role), members in by_task.items():
        tables["coverage"][task, role] = {
            "task_id": task, "evidence_role": role, "rows": len(members),
            "constructs": len({m["construct_id"] for m in members}),
            "studies": len({m["study_id"] for m in members}),
            "families": len({m["family_id"] for m in members}),
            "evidence_groups": len({
                tables["splits"][m["observation_id"]]["evidence_group"] for m in members
            }),
        }
    return tables


def write_snapshot(destination, tables, summary):
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent, prefix=".alkali-build-") as tmp:
        stage = Path(tmp)
        for name, columns in TABLES.items():
            with (stage / f"{name}.csv").open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=columns.split(), lineterminator="\n")
                writer.writeheader()
                table = tables[name]
                writer.writerows(table[key] for key in sorted(table))
        manifest = {
            "schema_version": SCHEMA_VERSION,
            **summary,
            "tables": {
                name: {"rows": len(tables[name]), "sha256": digest(stage / f"{name}.csv")}
                for name in TABLES
            },
        }
        (stage / "manifest.json").write_text(canonical(manifest) + "\n", encoding="utf-8")
        destination.mkdir(exist_ok=True)
        for path in sorted(stage.iterdir(), key=lambda path: path.name == "manifest.json"):
            path.replace(destination / path.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE.parents[1])
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--public", action="store_true")
    parser.add_argument("--expansion", action="store_true", help="Include the audited expansion sources")
    parser.add_argument("--bridge-update", action="store_true", help="Include expansion and bridge observations")
    parser.add_argument("--family-update", action="store_true", help="Include new families and sequence evidence review")
    parser.add_argument("--source-update", action="store_true", help="Include current source reconciliation and auxiliary observations")
    parser.add_argument("--report-update", action="store_true", help="Include expansion-report follow-up evidence")
    parser.add_argument("--report-followup", action="store_true", help="Include the local dairy enzyme review")
    parser.add_argument("--report-priority-update", action="store_true", help="Include the CelA203 source review")
    parser.add_argument("--report-affitin-review", action="store_true", help="Include the local Affitin source review")
    parser.add_argument("--review-sequences", action="store_true", help="Attach reviewed sequence evidence to the current local snapshot")
    args = parser.parse_args()
    if args.public and (args.report_followup or args.report_affitin_review or args.review_sequences):
        parser.error("--report-followup, --report-affitin-review and --review-sequences are local only")
    root = args.root.resolve()
    rows = [*iter_affinity(root), *iter_enzymes(root)]
    include_affitin = args.report_affitin_review or args.review_sequences
    include_priority = args.report_priority_update or include_affitin
    include_local_followup = not args.public and (args.report_followup or include_priority)
    include_report = args.report_update or include_local_followup or include_priority
    include_sources = args.source_update or include_report
    include_families = args.family_update or include_sources
    include_bridge = args.bridge_update or include_families
    include_expansion = args.expansion or include_bridge
    if include_expansion:
        from build_affinity_increment import iter_affinity_increment
        from build_auxiliary import iter_auxiliary
        from build_enzymes_increment import iter_enzymes_increment

        rows.extend(iter_affinity_increment(root))
        rows.extend(iter_enzymes_increment(root))
        rows.extend(iter_auxiliary(root))
        if not args.public:
            from build_chemical import iter_chemical

            rows.extend(iter_chemical(root))
    if include_bridge:
        from build_bridge_increment import iter_bridge_increment
        from build_observation_increment import iter_observation_increment

        rows.extend(iter_bridge_increment(root))
        rows.extend(iter_observation_increment(root))
    if include_families:
        from build_amy_y_increment import iter_amy_y_increment
        from build_family_increment import iter_family_increment
        from build_reference_increment import iter_reference_increment
        from promote_xynr import promote_xynr
        from qualify_affinity import qualify_affinity

        rows = [qualify_affinity(promote_xynr(row, root)) for row in rows]
        rows.extend(iter_amy_y_increment(root))
        rows.extend(iter_family_increment(root))
        rows.extend(iter_reference_increment(root))
    if include_sources:
        from build_monellin_increment import iter_monellin_increment

        rows.extend(iter_monellin_increment(root))
    if include_report:
        from build_report_enzyme_followup import (
            annotate_report_enzyme_followup, iter_report_enzyme_followup,
        )

        rows = [annotate_report_enzyme_followup(row) for row in rows]
        rows.extend(iter_report_enzyme_followup(root))
    if include_local_followup:
        from build_report_second_enzyme import iter_report_second_enzyme

        rows.extend(iter_report_second_enzyme(root))
    if include_priority:
        from build_report_priority_enzyme import iter_report_priority_enzyme

        rows.extend(iter_report_priority_enzyme(root))
    if include_affitin:
        from build_report_affitin_review import iter_report_affitin_review

        rows.extend(iter_report_affitin_review(root))
    if args.review_sequences:
        from attach_lu_variable_references import attach_lu_variable_references, attach_yan_fab_reference
        from attach_mannanase_references import PARENT_INPUT, attach_mannanase_references
        from attach_proprime_references import PROPRIME_ARCHIVE, attach_proprime_references
        from attach_report_affinity_references import attach_report_affinity_references

        mannanase_reviewed = attach_mannanase_references(root, rows)
        pro_prime_reviewed = attach_proprime_references(root, mannanase_reviewed)
        affinity_reviewed = (attach_report_affinity_references(row) for row in pro_prime_reviewed)
        rows = [attach_yan_fab_reference(row) for row in attach_lu_variable_references(root, affinity_reviewed)]
    selected = [row for row in rows if row["redistribution"] == "reviewed"] if args.public else rows
    if not selected:
        raise SystemExit("No observations meet the selected export scope.")
    input_names = {row["input_path"] for row in selected}
    if args.review_sequences:
        input_names.update((PARENT_INPUT.as_posix(), PROPRIME_ARCHIVE.as_posix()))
    summary = {
        "scope": "redistribution_reviewed" if args.public else "local",
        **({"expanded_sources": True} if include_expansion else {}),
        **({"bridge_sources": True} if include_bridge else {}),
        **({"family_sources_and_chain_review": True} if include_families else {}),
        **({"source_reconciliation_update": True} if include_sources else {}),
        **({"report_update": True} if include_report else {}),
        **({"report_followup": True} if include_local_followup else {}),
        **({"report_priority_update": True} if include_priority else {}),
        **({"report_affitin_review": True} if include_affitin else {}),
        **({"sequence_review": True} if args.review_sequences else {}),
        "partitions": {"development": len(selected), "blind_test": 0},
        "evidence_roles": dict(Counter(row["evidence_role"] for row in selected)),
        "sequence_statuses": dict(Counter(row["sequence_status"] for row in selected)),
        "known_inputs": {
            name: digest(root / name) for name in sorted(input_names)
        } if not args.public else {},
    }
    write_snapshot(args.output, normalize(selected), summary)
    print(f"{len(selected)} observations written to {args.output}")


if __name__ == "__main__":
    main()
