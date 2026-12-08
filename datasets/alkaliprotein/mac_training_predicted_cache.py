"""Add checked single-chain pilot geometry to a separate matched structure cohort."""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from os.path import relpath
from pathlib import Path
from statistics import median

import numpy as np
from build_report_views import digest
from mac_training_baselines import read_table
from mac_training_structure import read_csv, write_cache, write_csv
from verify_dataset import require

WORK = Path(__file__).resolve().parents[2] / "outputs/alkali-mac-training"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_cache(path):
    sidecar = read_json(path.with_suffix(".npz.json"))
    names = sidecar["feature_names"]
    require(
        digest(path) == sidecar["npz_sha256"] and len(set(names)) == len(names),
        f"Invalid cache fingerprint or feature names: {path}",
    )
    with np.load(path, allow_pickle=False) as data:
        identifiers, values = data["construct_id"], data["embeddings"]
        require(
            values.shape == (len(identifiers), len(names))
            and np.isfinite(values).all()
            and len(set(identifiers)) == len(identifiers),
            f"Invalid structure cache {path}",
        )
        return {
            str(cid): dict(zip(names, rv.tolist(), strict=True))
            for cid, rv in zip(identifiers, values, strict=True)
        }


def approved_chains(views, manifest):
    eligible = {
        row["construct_id"]
        for row in read_table(views, "observations.csv", manifest)
        if row["model_eligible"] == "true"
    }
    groups = {
        row["construct_id"]: json.loads(row["chains_json"])
        for row in read_table(views, "constructs.csv", manifest)
        if row["construct_id"] in eligible
    }
    return {key: value[0] for key, value in groups.items() if len(value) == 1}


def replay_sources(path):
    replay = read_json(path)
    base = path.parent
    predictions = []
    local = []
    for row in replay["predictions"]:
        record = base / row["pilot_directory"], row["task"], base / row["qc_report"]
        if row["core_report"] is None:
            predictions.append(record)
        else:
            local.append((*record, base / row["core_report"]))
    return (
        base / replay["views"],
        base / replay["experimental"],
        predictions,
        base / replay["queue"] if replay["queue"] is not None else None,
        local,
    )


def core_geometry_role(core, sample, residues):
    sites = core["tasks"][sample].get(
        "same_residue_confident_reference_ca", core["common_ca_count"]
    )
    require(
        isinstance(sites, int) and 0 <= sites <= residues,
        f"Invalid reference C-alpha count for {sample}",
    )
    return "core_geometry_reference" if sites >= 3 else "insufficient_confidence"


def pilot_timing(progress, timings, approved):
    measured = defaultdict(list)
    pending = defaultdict(int)
    for task in progress:
        if task["model_route"] != "single_chain_geometry":
            continue
        construct = task["construct_id"]
        require(construct in approved, f"Invalid single-chain timing task {construct}")
        length = len(approved[construct]["sequence"])
        first = ((length - 1) // 100) * 100 + 1
        band = f"{first:03d}-{first + 99:03d}"
        result = timings.get(construct)
        if result is not None:
            require(result["residues"] == length, f"Pilot timing length mismatch for {construct}")
            measured[band].append(result)
        elif task["current_pilot_state"] == "awaiting_msa_reference_or_inference":
            pending[band] += 1
    bins = {}
    for band in sorted(measured.keys() | pending.keys()):
        observed = measured.get(band, [])
        seconds = [result["inference_seconds"] for result in observed]
        p50 = median(seconds) if seconds else None
        bins[band] = {
            "completed_predictions": len(seconds),
            "pending_predictions": pending[band],
            "median_inference_seconds": p50,
            "max_process_peak_rss_bytes": max(
                (result["peak_rss_bytes"] for result in observed), default=None
            ),
            "pending_inference_seconds_at_observed_median": None
            if p50 is None
            else p50 * pending[band],
        }
    return {
        "scope": (
            "Mac CPU one-recycle public-alignment pilot; timings exclude alignment preparation "
            "and model loading. RSS is the process high-water mark at each completed prediction."
        ),
        "residue_bands": bins,
    }


def run(views, experimental, output, predictions, queue=None, core_predictions=()):
    manifest_path = views / "views_manifest.json"
    manifest = read_json(manifest_path)
    catalogue = read_json(experimental / "structure_catalogue.json")
    require(
        catalogue["views_manifest_sha256"] == digest(manifest_path), "Experimental view differs"
    )
    approved = approved_chains(views, manifest)
    quality = read_cache(experimental / "structure_quality.npz")
    geometry = read_cache(experimental / "structure_geometry.npz")
    mappings = {
        row["construct_id"]: row for row in read_csv(experimental / "reference_chain_mappings.csv")
    }
    require(quality.keys() == geometry.keys() == mappings.keys(), "Structure cohorts differ")
    qfields = list(next(iter(quality.values())))
    gfields = list(next(iter(geometry.values())))
    rows = [
        {
            "construct_id": cid,
            "source": "experimental",
            "role": "geometry_available",
            "sequence_sha256": row["assayed_chain_sha256"],
            "coordinate_sha256": row["coordinates_sha256"],
            "qc_sha256": "",
            "core_report_sha256": "",
        }
        for cid, row in sorted(mappings.items())
    ]
    accepted = set()
    core_only = {}
    timings = {}
    incoming = [(*record, None) for record in predictions] + list(core_predictions)
    for pilot_dir, sample, qc_file, core_file in incoming:
        pilot, qc = read_json(pilot_dir / "pilot_results.json"), read_json(qc_file)
        require(
            pilot["snapshot_manifest_sha256"] == manifest["snapshot_manifest_sha256"],
            "Pilot and assay snapshot differ",
        )
        candidates = [row for row in pilot["tasks"] if row["task"] == sample]
        require(len(candidates) == 1, f"Expected one completed instance of {sample}")
        (row,) = candidates
        cid = row["construct_id"]
        fingerprint = row["sequence_sha256"]
        timings.setdefault(cid, row)
        require(
            approved.get(cid, {}).get("sequence_sha256") == fingerprint == qc["sequence_sha256"],
            f"Assay input mismatch for {cid}",
        )
        for filename, key in (
            ("unrelaxed.pdb", "coordinate_sha256"),
            ("confidence.json", "confidence_json_sha256"),
        ):
            require(
                digest(pilot_dir / sample / filename)
                == row["artifacts_sha256"][filename]
                == qc[key],
                f"Inconsistent pilot or quality-control artifact for {cid}/{filename}",
            )
        source = qc["geometry_at_plddt_70"]
        if cid in mappings:
            role = "experimental_reference_preferred"
        elif core_file is not None:
            core = read_json(core_file)
            comparison = core["tasks"][sample]
            require(
                core["views_manifest_sha256"] == digest(manifest_path)
                and core["pilot_results_sha256"] == digest(pilot_dir / "pilot_results.json")
                and comparison["construct_id"] == cid,
                f"Core assessment differs from {sample}",
            )
            role = core_geometry_role(core, sample, row["residues"])
            require(cid not in core_only, f"Repeated core assessment {cid}")
            core_only[cid] = role
        elif source is None:
            role = "insufficient_confidence"
        else:
            require(
                cid not in accepted and qc["pae_available"], f"Duplicate or incomplete result {cid}"
            )
            new_quality = source["quality_after_masking"]
            new_geometry = source["contact_and_masked_chain_sasa_features"]
            require(
                new_quality.keys() == set(qfields) and new_geometry.keys() == set(gfields),
                f"Predicted descriptor fields changed for {cid}",
            )
            quality[cid] = {field: new_quality[field] for field in qfields}
            geometry[cid] = {field: new_geometry[field] for field in gfields}
            accepted.add(cid)
            role = "geometry_available"
        rows.append(
            {
                "construct_id": cid,
                "source": "af2_public_seed_msa",
                "role": role,
                "sequence_sha256": fingerprint,
                "coordinate_sha256": qc["coordinate_sha256"],
                "qc_sha256": digest(qc_file),
                "core_report_sha256": digest(core_file) if core_file else "",
            }
        )
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "structure_feature_sources.csv", rows)
    replay = {
        "views": relpath(views, output),
        "experimental": relpath(experimental, output),
        "queue": relpath(queue, output) if queue else None,
        "predictions": [
            {
                "pilot_directory": relpath(pilot_dir, output),
                "task": task,
                "qc_report": relpath(qc, output),
                "core_report": relpath(core, output) if core else None,
            }
            for pilot_dir, task, qc, core in incoming
        ],
    }
    replay_path = output / "structure_replay.json"
    replay_path.write_text(json.dumps(replay, indent=2) + "\n", encoding="utf-8")
    provenance = {
        "views_manifest_sha256": digest(manifest_path),
        "experimental_catalogue_sha256": digest(experimental / "structure_catalogue.json"),
        "source_manifest_sha256": digest(output / "structure_feature_sources.csv"),
        "replay_manifest_sha256": digest(replay_path),
        "new_af2_constructs": len(accepted),
        "available_constructs": len(quality),
        "core_only_predictions": len(core_only),
        "af2_masks": "pLDDT >= 70 per position, maximum directional PAE <= 10 A for contacts",
    }
    write_cache(output, "structure_quality.npz", quality, provenance)
    write_cache(output, "structure_geometry.npz", geometry, provenance)
    flags = {key: {"predicted_source": int(key in accepted)} for key in quality}
    write_cache(output, "structure_source.npz", flags, provenance)
    if queue:
        tasks = read_csv(queue)
        ids = {r["construct_id"] for r in tasks}
        require(len(tasks) == len(ids), "Pilot queue must contain one row per construct")
        progress = []
        for task in tasks:
            cid = task["construct_id"]
            state = "awaiting_msa_reference_or_inference"
            if cid in mappings:
                state = "experimental_geometry_available"
                if "expanded_exact_pdb" in task:
                    task["expanded_exact_pdb"] = mappings[cid]["pdb_id"]
                    task["updated_disposition"] = "exact_chain_covered"
                    task["next_step"] = "Use mapped experimental chain for chain geometry."
            elif cid in accepted:
                state = "predicted_geometry_available"
            elif cid in core_only:
                state = core_only[cid]
            elif task["model_route"] != "single_chain_geometry":
                state = "assembly_review_pending"
            progress.append({**task, "current_pilot_state": state})
        path = output / "pilot_progress.csv"
        write_csv(path, progress)
        provenance["pilot_progress_sha256"] = digest(path)
        provenance["pilot_progress_counts"] = {
            key: sum(r["current_pilot_state"] == key for r in progress)
            for key in sorted({r["current_pilot_state"] for r in progress})
        }
        provenance["pilot_timing"] = pilot_timing(progress, timings, approved)
    (output / "structure_feature_status.json").write_text(json.dumps(provenance, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--views", type=Path, default=WORK / "views")
    parser.add_argument("--experimental", type=Path, default=WORK / "structure-catalogue")
    parser.add_argument("--output", type=Path, default=WORK / "structure-qc/mixed-cohort")
    parser.add_argument("--queue", type=Path)
    parser.add_argument("--replay", type=Path)
    parser.add_argument(
        "--prediction",
        nargs=3,
        action="append",
        default=[],
        metavar=("PILOT_DIR", "SAMPLE", "QC_REPORT"),
    )
    parser.add_argument(
        "--core-prediction",
        nargs=4,
        action="append",
        default=[],
        metavar=("PILOT_DIR", "SAMPLE", "QC_REPORT", "CORE_REPORT"),
    )
    args = parser.parse_args()
    require(
        bool(args.replay) != bool(args.prediction or args.core_prediction),
        "Supply a replay manifest or select the approved prediction reports",
    )
    inputs = (
        args.views,
        args.experimental,
        [(Path(folder), name, Path(report)) for folder, name, report in args.prediction],
        args.queue,
        [
            (Path(folder), name, Path(report), Path(core))
            for folder, name, report, core in args.core_prediction
        ],
    )
    views, experimental, predictions, queue, core = (
        replay_sources(args.replay) if args.replay else inputs
    )
    run(views, experimental, args.output, predictions, queue, core)
