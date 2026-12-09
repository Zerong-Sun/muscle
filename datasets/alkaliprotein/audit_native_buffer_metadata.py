"""Recover the exposure buffer fields for the frozen native residual-activity cohort."""

import argparse
import csv
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

from mac_training_baselines import read_table
from mac_training_lock import TASK, UNIT

BAI = "10.1186/s12896-016-0310-9"
PMACY = "10.1007/s00253-023-12868-8"
XYNR = "10.1038/s41598-024-57819-z"
EXPECTED_COUNTS = {
    "10.1046/j.1432-1033.2002.03153.x": 5,
    BAI: 16,
    "10.1093/protein/1.4.319": 12,
    PMACY: 7,
    "10.1128/AEM.71.6.3285-3293.2005": 16,
    XYNR: 5,
    "10.1128/AEM.67.4.1744-1750.2001": 1,
}

# Each entry applies only to the verified source panel and pH range below.
REVIEWS = {
    "10.1046/j.1432-1033.2002.03153.x": (
        "sodium hydrogen phosphate/NaOH",
        0.1,
        (12, 12),
        "https://doi.org/10.1046/j.1432-1033.2002.03153.x",
        "Stability under alkaline conditions; Fig. 3",
    ),
    "10.1093/protein/1.4.319": (
        "potassium phosphate",
        0.1,
        (12, 12),
        "https://patents.google.com/patent/US5700676A/en",
        "Alkaline autolytic stability; Example 14 and Fig. 33",
    ),
    PMACY: (
        "sodium borate",
        0.1,
        (10, 13),
        "https://doi.org/10.1007/s00253-023-12868-8",
        "Biochemical characterization of PmAcy; Fig. 3B; WO2024246100A1 Fig. 2 for patent row",
    ),
    "10.1128/AEM.71.6.3285-3293.2005": (
        "phosphate",
        0.01,
        (9, 10.5),
        "https://journals.asm.org/doi/full/10.1128/aem.71.6.3285-3293.2005",
        "Enzyme inactivation at alkaline pH; Fig. 1 open bars",
    ),
    XYNR: (
        "carbonate-bicarbonate",
        0.1,
        (11, 11),
        "https://www.nature.com/articles/s41598-024-57819-z",
        "pH stability methods and Fig. 2; 45 uL buffer stock added to 5 uL enzyme solution",
    ),
    "10.1128/AEM.67.4.1744-1750.2001": (
        "Britton-Robinson",
        0.01,
        (11, 11),
        "https://journals.asm.org/doi/full/10.1128/aem.67.4.1744-1750.2001",
        "Effect of pH on activity and stability; enzyme preincubation rather than assay buffer",
    ),
}
BAI_LOCATOR = "pH activity profile and pH stability of the wild type and mutants; Fig. 2B"


def recover_buffers(rows):
    if Counter(row["study_id"] for row in rows) != EXPECTED_COUNTS:
        raise ValueError("Native cohort differs from the source-reviewed frozen rows")
    recovered = []
    for row in rows:
        study = row["study_id"]
        ph = float(row["exposure_ph"])
        metadata = json.loads(row["exposure_metadata_json"])
        if study == BAI:
            if ph not in {8.5, 9, 9.5, 10}:
                raise ValueError(f"Unexpected Xyn11A-LC buffer condition at pH {ph}")
            buffer = "boric acid/borate" if ph <= 9 else "borate/NaOH"
            concentration, source, locator = 0.05, f"https://doi.org/{BAI}", BAI_LOCATOR
        else:
            buffer, concentration, (low, high), source, locator = REVIEWS[study]
            if not low <= ph <= high:
                raise ValueError(f"Unreviewed buffer condition for {study} at pH {ph}")
            if study == PMACY and "patents.google.com" in row["source_url"]:
                source = row["source_url"]
                locator = "Fig. 2 and detailed description, pH stability of PmAcy"
        basis = "buffer_stock_before_mixing" if study == XYNR else "reported_incubation_buffer"
        recovered.append(
            {
                "observation_id": row["observation_id"],
                "exposure_id": row["exposure_id"],
                "study_id": study,
                "exposure_ph": row["exposure_ph"],
                "frozen_exposure_buffer_text": metadata.get("buffer"),
                "frozen_exposure_buffer_molar": metadata.get("buffer_molar"),
                "reviewed_buffer_name": buffer,
                "reported_buffer_molar": concentration,
                "concentration_basis": basis,
                "reviewed_exposure_buffer_molar": concentration if study != XYNR else None,
                "source": source,
                "source_locator": locator,
            }
        )
    return recovered


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("views_directory", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    view = args.views_directory
    manifest = view / "views_manifest.json"
    observations = read_table(
        view, "observations.csv", json.loads(manifest.read_text(encoding="utf-8"))
    )
    native = [
        row
        for row in observations
        if row["model_eligible"] == "true" and row["task_id"] == TASK and row["unit"] == UNIT
    ]
    rows = recover_buffers(native)
    output = args.output_directory
    output.mkdir(parents=True, exist_ok=True)
    with (output / "native_buffer_overlay.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "views_manifest_sha256": sha256(manifest.read_bytes()).hexdigest(),
        "native_rows": len(rows),
        "buffer_text_before": sum(bool(row["frozen_exposure_buffer_text"]) for row in rows),
        "buffer_name_after": len(rows),
        "exposure_buffer_molar_before": sum(
            row["frozen_exposure_buffer_molar"] is not None for row in rows
        ),
        "exposure_buffer_molar_after": sum(
            row["reviewed_exposure_buffer_molar"] is not None for row in rows
        ),
        "stock_concentration_only": sum(
            row["concentration_basis"] == "buffer_stock_before_mixing" for row in rows
        ),
        "counts_by_reviewed_buffer": dict(Counter(row["reviewed_buffer_name"] for row in rows)),
    }
    (output / "coverage.json").write_text(
        json.dumps(summary, allow_nan=False, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
