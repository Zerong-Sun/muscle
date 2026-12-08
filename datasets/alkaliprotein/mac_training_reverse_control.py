"""Measure label-free ESM-2 sensitivity to residue order in the reviewed industrial cohort."""

import argparse
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from build_report_views import digest
from mac_training_baselines import read_table
from verify_dataset import require

TASK = "enzyme_residual_activity_after_alkali"
REVIEWED_STUDIES = {
    "10.1038/s41598-024-57819-z",
    "10.1186/s12896-016-0310-9",
    "10.1128/AEM.67.4.1744-1750.2001",
    "10.1046/j.1432-1033.2002.03153.x",
    "10.1093/protein/1.4.319",
    "10.1128/AEM.71.6.3285-3293.2005",
    "10.1007/s00253-023-12868-8",
}
CHAIN_FIELDS = (
    "construct_id",
    "chain_id",
    "sequence_sha256",
    "sequence",
    "chain_role",
    "copy_number",
)


def embeddings(path):
    meta = json.loads(path.with_suffix(".npz.json").read_text(encoding="utf-8"))
    require(
        meta["model"] == "35m" and digest(path) == meta["npz_sha256"], "Cache provenance differs"
    )
    with np.load(path, allow_pickle=False) as data:
        ids = data["sequence_sha256"].tolist()
        values = data["embeddings"]
    require(
        len(ids) == len(set(ids)) == len(values)
        and values.shape[1] == 480
        and np.isfinite(values).all(),
        "Unexpected ESM-2 cache dimensions, keys or values",
    )
    return dict(zip(ids, values, strict=True)), meta


def run(views, native_cache, checkpoint, output):
    freeze = views / "views_manifest.json"
    manifest = json.loads(freeze.read_text(encoding="utf-8"))
    studies = {}
    for row in read_table(views, "observations.csv", manifest):
        if row["model_eligible"] == "true" and row["task_id"] == TASK:
            studies[row["construct_id"]] = row["study_id"]
    require(set(studies.values()) == REVIEWED_STUDIES, "The reviewed industrial cohort changed")
    cohort, reversed_chains, reversed_by_native = {}, [], {}
    for row in read_table(views, "constructs.csv", manifest):
        cid = row["construct_id"]
        if cid not in studies:
            continue
        (chain,) = json.loads(row["chains_json"])
        seq = chain["sequence"]
        native_id = hashlib.sha256(seq.encode("ascii")).hexdigest()
        require(native_id == chain["sequence_sha256"], "Native sequence differs from freeze")
        cohort[native_id] = cid
        reverse = seq[::-1]
        reverse_id = hashlib.sha256(reverse.encode("ascii")).hexdigest()
        require(native_id != reverse_id, "The control must change residue order")
        reversed_by_native[native_id] = reverse_id
        reversed_chains.append({**chain, "sequence": reverse, "sequence_sha256": reverse_id})
    require(
        len(cohort) == len(studies) == len(set(reversed_by_native.values())), "Incomplete cohort"
    )

    with TemporaryDirectory(prefix="alkali-order-control-") as directory:
        chains_path = Path(directory) / "chains.csv"
        cache = Path(directory) / "reversed.npz"
        with chains_path.open("w", encoding="ascii", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=CHAIN_FIELDS, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(reversed_chains)
        subprocess.run(
            [
                sys.executable,
                str(Path(__file__).with_name("mac_training_embeddings.py")),
                "--chains",
                str(chains_path),
                "--checkpoint-dir",
                str(checkpoint),
                "--model",
                "35m",
                "--device",
                "mps",
                "--max-batch-size",
                "2",
                "--cpu-threads",
                "1",
                "--output",
                str(cache),
            ],
            check=True,
        )
        reversed_vectors, reverse_meta = embeddings(cache)

    native_vectors, native_meta = embeddings(native_cache)
    require(
        native_meta["weights_sha256"] == reverse_meta["weights_sha256"]
        and set(cohort) <= native_vectors.keys()
        and set(reversed_by_native.values()) == reversed_vectors.keys(),
        "Native and control checkpoint or coverage differs",
    )
    ids = sorted(cohort)
    native = np.asarray([native_vectors[key] for key in ids], dtype=float)
    reverse = np.asarray([reversed_vectors[reversed_by_native[key]] for key in ids], dtype=float)
    norm_native, norm_reverse = np.linalg.norm(native, axis=1), np.linalg.norm(reverse, axis=1)
    require(min(norm_native.min(), norm_reverse.min()) > 0, "Unexpected zero embedding")
    similarity = (reverse / norm_reverse[:, None]) @ (native / norm_native[:, None]).T
    rows = [
        {
            "construct_id": cohort[key],
            "study_id": studies[cohort[key]],
            "native_sequence_sha256": key,
            "native_reverse_cosine": similarity[i, i],
            "native_is_reverse_nearest": int(similarity[i].argmax() == i),
        }
        for i, key in enumerate(ids)
    ]
    output.mkdir(parents=True, exist_ok=True)
    table = output / "residue_order_control.csv"
    with table.open("w", encoding="ascii", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    values = np.diag(similarity)
    result = {
        "scope": "label-free residue-order perturbation of reviewed public industrial assay chains",
        "views_manifest_sha256": digest(freeze),
        "native_embeddings_sha256": digest(native_cache),
        "weights_sha256": reverse_meta["weights_sha256"],
        "results_sha256": digest(table),
        "pairs": len(rows),
        "studies": len(REVIEWED_STUDIES),
        "added_training_labels": 0,
        "native_reverse_cosine": {
            "minimum": values.min(),
            "median": np.median(values),
            "maximum": values.max(),
        },
        "native_is_reverse_nearest": sum(row["native_is_reverse_nearest"] for row in rows),
    }
    (output / "residue_order_control.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("views", "native_cache", "checkpoint", "output"):
        parser.add_argument(name, type=Path)
    opts = parser.parse_args()
    run(opts.views, opts.native_cache, opts.checkpoint, opts.output)
