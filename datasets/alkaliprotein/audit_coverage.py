"""Measure exposure completeness, time support, and shared-panel evidence."""

import argparse
from collections import defaultdict
import csv
from hashlib import file_digest
import json
from pathlib import Path

from verify_dataset import verify


def count_fields(members, exposures):
    conditions = [exposures[row["exposure_id"]] for row in members]
    return {
        "pH_stated": sum(bool(e["ph"]) for e in conditions),
        "alkali_molar_stated": sum(bool(e["alkali_molar"]) for e in conditions),
        "temperature_stated": sum(bool(e["temperature_c"]) for e in conditions),
        "duration_stated": sum(bool(e["duration_h"]) for e in conditions),
        "exposure_core_complete": sum(
            bool((e["ph"] or e["alkali_molar"]) and e["temperature_c"] and e["duration_h"])
            for e in conditions
        ),
        "pre_and_post_stated": sum(bool(row["pre"] and row["post"]) for row in members),
        "denominator_stated": sum(bool(row["denominator"]) for row in members),
    }


def task_support(observations, exposures):
    tasks = defaultdict(list)
    for row in observations:
        if row["candidate_status"] == "direct_full_sequence_candidate":
            tasks[row["task_id"], row["domain"], row["unit"]].append(row)
    summary = []
    for (task, domain, unit), rows in sorted(tasks.items()):
        families = defaultdict(set)
        studies = defaultdict(set)
        for row in rows:
            families[row["family_id"]].add(row["study_id"])
            studies[row["study_id"]].add(row["family_id"])
        summary.append({
            "task": task, "domain": domain, "unit": unit,
            "candidate_rows": len(rows),
            "constructs": len({row["construct_id"] for row in rows}),
            "studies": len(studies),
            "families": len(families),
            "all_studies_single_family": all(len(v) == 1 for v in studies.values()),
            "all_families_single_study": all(len(v) == 1 for v in families.values()),
            **count_fields(rows, exposures),
        })
    return summary


def time_support(observations, exposures):
    conditions = defaultdict(set)
    for row in observations:
        if row["candidate_status"] != "direct_full_sequence_candidate":
            continue
        e = exposures[row["exposure_id"]]
        if not ((e["ph"] or e["alkali_molar"]) and e["temperature_c"] and e["duration_h"]):
            continue
        key = (
            row["construct_id"], row["task_id"], row["unit"], row["study_id"], row["readout_id"],
            e["ph"], e["alkali"], e["alkali_molar"], e["temperature_c"], e["cycles"],
        )
        conditions[key].add(float(e["duration_h"]))
    return [
        {
            **dict(zip((
                "construct_id", "task_id", "unit", "study_id", "readout_id",
                "ph", "alkali", "alkali_molar", "temperature_c", "cycles",
            ), key, strict=True)),
            "durations_h": sorted(values),
        }
        for key, values in sorted(conditions.items()) if len(values) > 1
    ]


def shared_panel_support(observations, exposures):
    panels = defaultdict(list)
    for row in observations:
        # Explicit source panel identifiers are stored in the measurement metadata.
        measurement = json.loads(row["measurement_json"])
        panel_id = measurement.get("bridge_panel_id")
        sample_id = measurement.get("bridge_sample_id")
        if panel_id or sample_id:
            key = (row["study_id"], row["construct_id"], panel_id or "", sample_id or "")
            panels[key].append(row)
    result = []
    for key, rows in sorted(panels.items()):
        tasks = sorted({row["task_id"] for row in rows})
        if len(tasks) < 2:
            continue
        exposure_ids = sorted({row["exposure_id"] for row in rows})
        stress = [exposures[exposure_id] for exposure_id in exposure_ids]
        conflicts = [
            field for field in ("ph", "alkali", "alkali_molar", "temperature_c", "duration_h", "cycles")
            if len({
                condition[field].casefold() if field == "alkali" else float(condition[field])
                for condition in stress if condition[field]
            }) > 1
        ]
        result.append({
            "study_id": key[0], "construct_id": key[1],
            "exposure_ids": exposure_ids,
            "panel_id": key[2] or None, "sample_id": key[3] or None,
            "verified_shared_sample": bool(key[3]) and not conflicts,
            "conflicting_stress_fields": conflicts,
            "tasks": tasks,
            "observation_ids": sorted(row["observation_id"] for row in rows),
        })
    return result


def audit(snapshot, destination):
    tables = verify(snapshot)
    observations = tables["observations"]
    candidate_rows = [
        row for row in observations if row["candidate_status"] == "direct_full_sequence_candidate"
    ]
    exposures = {row["exposure_id"]: row for row in tables["exposures"]}
    task_summary = task_support(observations, exposures)
    with (snapshot / "manifest.json").open("rb") as handle:
        snap_hash = file_digest(handle, "sha256").hexdigest()
    result = {
        "snapshot_manifest_sha256": snap_hash,
        "exposure_core_fields": "stated pH or alkali molarity, with temperature and exposure duration",
        "candidate_rows": len(candidate_rows),
        "condition_counts": count_fields(candidate_rows, exposures),
        "time_groups": time_support(observations, exposures),
        "shared_panels": shared_panel_support(observations, exposures),
        "groups_note": "Time groups require fields listed in each group; unreported variables remain unknown.",
    }
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "condition_coverage.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    with (destination / "study_family_coverage.csv").open("w", encoding="utf-8", newline="") as handle:
        if task_summary:
            writer = csv.DictWriter(handle, fieldnames=list(task_summary[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(task_summary)
    print(f"{len(candidate_rows)} direct full-chain candidates across {len(task_summary)} tasks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    audit(args.snapshot, args.destination)
