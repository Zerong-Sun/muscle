"""Match archived out-of-fold prediction records to present-day observation IDs."""

import argparse
from collections import defaultdict
import csv
from hashlib import file_digest
import json
import math
from pathlib import Path

from verify_dataset import verify

ARCHIVES = (
    Path("outputs/alkali-score-v0.2/runs/comparison/predictions.csv"),
    Path("outputs/alkali-next/dbc-calibration/replay/predictions.csv"),
)
SOURCE_ALIASES = {
    "bestchrom_bz_ep4471051a1": "EP4471051A1",
    "bestchrom_c_us20250154208a1": "US20250154208A1",
    "cytiva_ep3455242b1_tables_1_5": "EP3455242B1",
}


def sha(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def match_archive(path, index):
    grouped = defaultdict(list)
    unmatched, ambiguous, conflict = 0, 0, 0
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            matches = index[row["measurement_id"]]
            if source := row.get("source_id"):
                canonical_source = SOURCE_ALIASES.get(source, source)
                matches = [match for match in matches if match["source_id"] == canonical_source]
            if not matches:
                unmatched += 1
                continue
            if len(matches) != 1:
                ambiguous += 1
                continue
            observation = matches[0]
            if (observation["label_kind"] != "point" or observation["unit"] != "percent"
                    or not math.isclose(float(row["observed_pct"]), float(observation["value"]),
                                        rel_tol=0, abs_tol=0.0001)):
                conflict += 1
                continue
            key = (row["protocol"], row["fold"], row["method"])
            grouped[key].append((
                observation["observation_id"],
                abs(float(row["predicted_pct"]) - float(row["observed_pct"])),
            ))
    return {
        "sha256": sha(path),
        "matched_prediction_rows": sum(map(len, grouped.values())),
        "unique_observations": len({key for vals in grouped.values() for key, _ in vals}),
        "unmatched_prediction_rows": unmatched,
        "ambiguous_prediction_rows": ambiguous,
        "label_conflicts": conflict,
        "archived_fold_results": [
            {
                "protocol": protocol, "archived_fold": fold, "method": method,
                "prediction_rows": len(values),
                "observation_ids": sorted({key for key, _ in values}),
                "mean_absolute_error_pp_on_matched_rows": sum(err for _, err in values) / len(values),
            }
            for (protocol, fold, method), values in sorted(grouped.items())
        ],
    }


def audit(snapshot, destination, root):
    tabs = verify(snapshot)
    index = defaultdict(list)
    for row in tabs["observations"]:
        index[row["local_id"]].append(row)
    archives = {str(path): match_archive(root / path, index) for path in ARCHIVES}
    report = {
        "snapshot_manifest_sha256": sha(snapshot / "manifest.json"),
        "scope": "Published retrospective archive reconciliation; original folds retained.",
        "archives": archives,
    }
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "archived_prediction_coverage.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    for name, archive in archives.items():
        print(f"{name}: {archive['matched_prediction_rows']:,} archived rows matched.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    args = parser.parse_args()
    audit(args.snapshot, args.destination, args.root)
