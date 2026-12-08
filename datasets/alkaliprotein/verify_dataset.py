"""Verify a normalized snapshot independently of the upstream inputs."""

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from hashlib import sha256
from io import StringIO
from pathlib import Path

LABEL_FIELDS = {
    "point": {"value"},
    "interval": {"lower", "upper"},
    "left_censored": {"upper"},
    "right_censored": {"lower"},
    "qualitative": set(),
}
PRIMARY_KEYS = {
    "constructs": ("construct_id",),
    "chains": ("chain_id",),
    "exposures": ("exposure_id",),
    "protocol_steps": ("exposure_id", "step_number"),
    "readout_protocols": ("readout_id",),
    "observations": ("observation_id",),
    "site_measurements": ("observation_id", "site_number"),
    "sources": ("source_id",),
    "tasks": ("task_id", "domain", "unit"),
    "splits": ("observation_id",),
    "coverage": ("task_id", "evidence_role"),
    "development_folds": ("fold_id", "observation_id"),
}
FOREIGN_KEYS = (
    ("chains", "construct_id", "constructs"),
    ("observations", "construct_id", "constructs"),
    ("observations", "source_id", "sources"),
    ("observations", "exposure_id", "exposures"),
    ("observations", "readout_id", "readout_protocols"),
    ("protocol_steps", "exposure_id", "exposures"),
    ("site_measurements", "observation_id", "observations"),
    ("splits", "observation_id", "observations"),
    ("development_folds", "observation_id", "observations"),
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_checked_table(path, entry, primary_key):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == entry["sha256"], f"{path.stem}: hash")
    reader = csv.DictReader(StringIO(data.decode("utf-8-sig"), newline=""))
    fields = reader.fieldnames or []
    require(
        len(set(fields)) == len(fields) and all(fields) and set(primary_key) <= set(fields),
        f"{path.stem}: invalid or repeated CSV header",
    )
    rows = list(reader)
    require(
        all(None not in row and None not in row.values() for row in rows),
        f"{path.stem}: row does not match its columns",
    )
    require(len(rows) == entry["rows"], f"{path.stem}: incorrect row count")
    keys = [tuple(row[key] for key in primary_key) for row in rows]
    require(
        len(set(keys)) == len(rows) and all(all(key) for key in keys), f"{path.stem}: invalid keys"
    )
    return rows


def verify(path):
    manifest = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
    require(manifest["scope"] in {"local", "redistribution_reviewed"}, "Unknown snapshot scope")
    require(
        set(manifest["tables"]) == set(PRIMARY_KEYS), "Manifest table list does not match schema"
    )
    tables = {
        name: read_checked_table(path / f"{name}.csv", entry, PRIMARY_KEYS[name])
        for name, entry in manifest["tables"].items()
    }

    for table, key, target in FOREIGN_KEYS:
        foreign = {row[key] for row in tables[table]}
        canonical = {row[key] for row in tables[target]}
        require(foreign <= canonical, f"{table}.{key}: missing rows in {target}")

    observation_ids = {row["observation_id"] for row in tables["observations"]}
    splits = {row["observation_id"]: row for row in tables["splits"]}
    require(set(splits) == observation_ids, "Missing development membership")
    require(
        all(row["partition"] == "development" for row in splits.values()), "Unexpected partition"
    )
    require(
        manifest["partitions"] == {"development": len(splits), "blind_test": 0},
        "Reported split counts do not match manifest",
    )
    construct_status = {row["construct_id"]: row["sequence_status"] for row in tables["constructs"]}
    sequenced_constructs = {row["construct_id"] for row in tables["chains"]}
    task_keys = {(row["task_id"], row["domain"], row["unit"]) for row in tables["tasks"]}
    source_urls = {
        row["source_id"]: set(json.loads(row["source_urls_json"])) for row in tables["sources"]
    }
    protected_groups = defaultdict(set)
    construct_groups = defaultdict(set)
    by_task = defaultdict(list)
    direct_fingerprints = Counter()
    for row in tables["observations"]:
        identifier = row["observation_id"]
        fields = {key for key in ("value", "lower", "upper") if row[key]}
        require(fields == LABEL_FIELDS.get(row["label_kind"]), f"{identifier}: label fields")
        require(
            all(math.isfinite(float(row[field])) for field in fields),
            f"{identifier}: non-finite label",
        )
        if fields == {"lower", "upper"}:
            require(float(row["lower"]) <= float(row["upper"]), f"{identifier}: inverted bounds")
        require(
            (row["task_id"], row["domain"], row["unit"]) in task_keys,
            f"{identifier}: task dictionary mismatch",
        )
        require(
            row["source_url"] in source_urls[row["source_id"]], f"{identifier}: source URL mismatch"
        )
        if row["candidate_status"] == "direct_full_sequence_candidate":
            require(
                row["evidence_role"] == "direct"
                and not row["duplicate_of"]
                and row["label_kind"] != "qualitative"
                and row["construct_id"] in sequenced_constructs
                and construct_status[row["construct_id"]]
                in {"verified_complete", "verified_reconstructed"},
                f"{identifier}: eligibility",
            )
        if manifest["scope"] == "redistribution_reviewed":
            require(
                row["redistribution"] == "reviewed" and row["rights_basis"],
                f"{identifier}: missing redistribution basis",
            )
        group = splits[identifier]["evidence_group"]
        require(group.strip(), f"{identifier}: missing evidence group")
        construct_groups[row["construct_id"]].add(group)
        for key in ("construct_id", "family_id", "study_id", "parent_id"):
            if row[key]:
                protected_groups[key, row[key]].add(group)
        exact_group = splits[identifier]["exact_construct_group"]
        if exact_group:
            protected_groups["exact_construct_group", exact_group].add(group)
        by_task[row["task_id"], row["evidence_role"]].append(row)
        if row["evidence_role"] == "direct":
            fields = (
                "source_url",
                "source_locator",
                "task_id",
                "construct_id",
                "exposure_id",
                "readout_id",
                "batch_id",
                "label_kind",
                "value",
                "lower",
                "upper",
            )
            direct_fingerprints[tuple(row[field] for field in fields)] += 1
    require(
        all(count == 1 for count in direct_fingerprints.values()), "Repeated direct observations"
    )
    for key, groups in protected_groups.items():
        require(len(groups) == 1, f"{key}: linked across multiple evidence groups")
    observations = {row["observation_id"]: row for row in tables["observations"]}
    folds = defaultdict(list)
    for row in tables["development_folds"]:
        folds[row["fold_id"]].append(row)
    candidate_ids = {
        row["observation_id"]
        for row in tables["observations"]
        if row["candidate_status"] == "direct_full_sequence_candidate"
    }
    held_columns = {"leave_study_out": "study_id", "leave_family_out": "family_id"}
    expected_folds = {
        (protocol, observations[row_id][column])
        for protocol, column in held_columns.items()
        for row_id in candidate_ids
    }
    observed_folds = set()
    for fold_id, members in folds.items():
        require(
            {row["observation_id"] for row in members} == candidate_ids,
            f"{fold_id}: missing candidate",
        )
        tested = [row for row in members if row["assignment"] == "test"]
        trained = [row for row in members if row["assignment"] == "train"]
        require(tested, f"{fold_id}: empty test")
        stored_scope = {(row["protocol"], row["held_out"]) for row in members}
        require(len(stored_scope) == 1, f"{fold_id}: incompatible fold metadata")
        protocol, held_out = stored_scope.pop()
        require(
            (protocol, held_out) in expected_folds - observed_folds,
            f"{fold_id}: unknown or repeated holdout scope",
        )
        observed_folds.add((protocol, held_out))
        column = held_columns[protocol]
        require(
            {r["observation_id"] for r in tested}
            == {row_id for row_id in candidate_ids if observations[row_id][column] == held_out},
            f"{fold_id}: held-out scope",
        )
        train_groups = {splits[row["observation_id"]]["evidence_group"] for row in trained}
        test_groups = {splits[row["observation_id"]]["evidence_group"] for row in tested}
        require(not train_groups & test_groups, f"{fold_id}: train/test leakage")
        study_counts = defaultdict(set)
        for row in trained:
            observation = observations[row["observation_id"]]
            key = (observation["task_id"], observation["unit"], observation["domain"])
            study_counts[key].add(observation["study_id"])
        for row in members:
            obs = observations[row["observation_id"]]
            if obs[column] == held_out:
                expected_assignment = "test"
            elif splits[obs["observation_id"]]["evidence_group"] in test_groups:
                expected_assignment = "excluded_linked_evidence"
            else:
                expected_assignment = "train"
            require(
                row["assignment"] == expected_assignment,
                f"{fold_id}: incorrect development assignment",
            )
        for row in members:
            obs = observations[row["observation_id"]]
            key = (obs["task_id"], obs["unit"], obs["domain"])
            require(
                row["scorable"] == str(len(study_counts[key]) >= 2).lower(),
                f"{fold_id}: scorable flag",
            )
    require(observed_folds == expected_folds, "Missing development holdout")
    chain_groups = defaultdict(set)
    for row in tables["chains"]:
        require(row["sequence"].strip(), f"{row['chain_id']}: empty sequence")
        require(
            sha256(row["sequence"].encode()).hexdigest() == row["sequence_sha256"],
            f"{row['chain_id']}: sequence hash",
        )
        chain_groups[row["sequence_sha256"]].update(construct_groups[row["construct_id"]])
    require(
        all(len(groups) == 1 for groups in chain_groups.values()),
        "Exact chain crosses evidence groups",
    )
    coverage = {(row["task_id"], row["evidence_role"]): row for row in tables["coverage"]}
    require(set(coverage) == set(by_task), "Coverage table keys do not match observations")
    for task, rows in by_task.items():
        expected = {
            "rows": len(rows),
            "constructs": len({r["construct_id"] for r in rows}),
            "studies": len({r["study_id"] for r in rows}),
            "families": len({r["family_id"] for r in rows}),
            "evidence_groups": len({splits[r["observation_id"]]["evidence_group"] for r in rows}),
        }
        require(
            all(int(coverage[task][key]) == value for key, value in expected.items()),
            f"{task}: coverage mismatch",
        )
    return tables


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    args = parser.parse_args()
    result = verify(args.snapshot)
    print(f"Verified {len(result['observations'])} observations across {len(result)} tables.")
