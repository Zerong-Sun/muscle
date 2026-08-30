from __future__ import annotations

import json
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any

from .io import load_jsonl, load_model, sha256_file, write_json
from .models import BenchmarkCondition, RunRecord, RunStatus, SplitManifest, is_real_gpu_run
from .registry import load_cards, validate_registry


def _real_successes(runs: list[RunRecord]) -> list[RunRecord]:
    return [
        run
        for run in runs
        if run.status == RunStatus.SUCCESS and is_real_gpu_run(run)
    ]


def _repeatability_report(runs: list[RunRecord]) -> dict[str, Any]:
    groups: dict[tuple[str, str, int, str], list[float]] = defaultdict(list)
    for run in _real_successes(runs):
        groups[(run.model_name, run.condition_id, run.batch_size, run.cache_mode)].append(
            run.wall_seconds
        )
    measurements: list[dict[str, Any]] = []
    coefficients: list[float] = []
    successful_models = {run.model_name for run in _real_successes(runs)}
    repeated_models: set[str] = set()
    for key, values in sorted(groups.items()):
        if len(values) < 2:
            continue
        mean = statistics.mean(values)
        coefficient = statistics.pstdev(values) / mean if mean else None
        if coefficient is not None:
            coefficients.append(coefficient)
            repeated_models.add(key[0])
        measurements.append(
            {
                "model_name": key[0],
                "condition_id": key[1],
                "batch_size": key[2],
                "cache_mode": key[3],
                "samples": len(values),
                "mean_wall_seconds": mean,
                "coefficient_of_variation": coefficient,
                "passes_20_percent": coefficient is not None and coefficient < 0.2,
            }
        )
    return {
        "real_repeated_group_count": len(measurements),
        "maximum_coefficient_of_variation": max(coefficients) if coefficients else None,
        "repeated_models": sorted(repeated_models),
        "missing_models": sorted(successful_models - repeated_models),
        "passes": bool(coefficients)
        and max(coefficients) < 0.2
        and successful_models == repeated_models,
        "groups": measurements,
        "note": "MOCK-GPU measurements are excluded.",
    }


def _lineage_report(runs: list[RunRecord]) -> dict[str, Any]:
    real = _real_successes(runs)
    missing = []
    for run in real:
        fields = []
        if not run.run_id:
            fields.append("run_id")
        if not run.condition_id:
            fields.append("condition_id")
        if not run.config_hash:
            fields.append("config_hash")
        if not run.model_version:
            fields.append("model_version")
        if not run.model_commit:
            fields.append("model_commit")
        if not run.checkpoint_sha256:
            fields.append("checkpoint_sha256")
        if not run.container_digest:
            fields.append("container_digest")
        if not run.training_data_cutoff:
            fields.append("training_data_cutoff")
        if not run.license_snapshot_sha256:
            fields.append("license_snapshot_sha256")
        if not run.gpu_uuids:
            fields.append("gpu_uuids")
        if not run.artifacts:
            fields.append("artifacts")
        if fields:
            missing.append({"run_id": run.run_id, "missing": fields})
    return {
        "real_success_count": len(real),
        "complete_count": len(real) - len(missing),
        "coverage": (len(real) - len(missing)) / len(real) if real else 0.0,
        "missing": missing,
    }


def _leakage_report(root: Path) -> dict[str, Any]:
    public_path = root / "p0/benchmarks/v1/public.jsonl"
    manifest_path = root / "p0/benchmarks/v1/split-manifest.json"
    plaintext_candidates = [
        path
        for path in (root / "p0").rglob("*")
        if path.is_file()
        and "holdout" in path.name.lower()
        and path.suffix.lower() in {".json", ".jsonl", ".yaml", ".yml", ".csv", ".tsv"}
    ]
    report: dict[str, Any] = {
        "plaintext_holdout_candidates": [
            str(path.relative_to(root)) for path in plaintext_candidates
        ],
        "holdout_plaintext_absent": not plaintext_candidates,
        "frozen_benchmark_available": public_path.exists() and manifest_path.exists(),
    }
    if public_path.exists() and manifest_path.exists():
        public = [
            value
            for value in load_jsonl(public_path, BenchmarkCondition)
            if isinstance(value, BenchmarkCondition)
        ]
        manifest = load_model(manifest_path, SplitManifest)
        report.update(
            {
                "public_count": len(public),
                "semantic_unique_count": len({value.dedup_key for value in public}),
                "public_sha256_matches": sha256_file(public_path)
                == manifest.public_sha256,
                "split_strategy": manifest.split_strategy,
                "latest_training_cutoff": manifest.latest_training_cutoff,
            }
        )
    return report


def write_supporting_evidence(root: Path) -> list[Path]:
    evidence_dir = root / "p0/evidence"
    evidence_dir.mkdir(parents=True, exist_ok=True)
    cards = load_cards(root / "p0/model_cards")
    runs_path = root / "outputs/p0/pilot/runs.jsonl"
    runs = (
        [value for value in load_jsonl(runs_path, RunRecord) if isinstance(value, RunRecord)]
        if runs_path.exists()
        else []
    )
    outputs: list[Path] = []

    reports = {
        "model-registry.json": {
            "validation": validate_registry(root / "p0/model_cards"),
            "cards": [card.model_dump(mode="json", exclude_none=True) for card in cards],
        },
        "license-matrix.json": {
            "models": [
                {
                    "model_name": card.model_name,
                    "role": card.role,
                    "access_tier": card.access_tier,
                    "code_license": card.license.code_license,
                    "weight_license": card.license.weight_license,
                    "output_terms": card.license.output_terms,
                    "inference_allowed": card.license.inference_allowed,
                    "output_training_allowed": card.license.output_training_allowed,
                    "snapshot_sha256": card.license.snapshot_sha256,
                    "reviewed_at": card.license.reviewed_at,
                    "training_view_eligible": card.eligible_for_training_view,
                }
                for card in cards
            ]
        },
        "repeatability-report.json": _repeatability_report(runs),
        "lineage-audit.json": _lineage_report(runs),
        "leakage-audit.json": _leakage_report(root),
        "failure-samples.json": {
            "failed_run_count": sum(run.status == RunStatus.FAILED for run in runs),
            "runs": [
                {
                    "run_id": run.run_id,
                    "model_name": run.model_name,
                    "condition_id": run.condition_id,
                    "failure_class": run.failure_class,
                    "retry_count": run.retry_count,
                    "stderr_tail": run.stderr_tail,
                }
                for run in runs
                if run.status == RunStatus.FAILED
            ],
        },
    }
    source_report_path = evidence_dir / "benchmark-source-report.json"
    manifest_path = root / "p0/benchmarks/v1/split-manifest.json"
    reports["benchmark-datasheet.json"] = {
        "primary_endpoint": "binder independent-judge unique success per GPU-hour",
        "transfer_endpoint": "official MotifBench v1 metrics",
        "source_build": (
            json.loads(source_report_path.read_text()) if source_report_path.exists() else None
        ),
        "frozen_manifest": (
            json.loads(manifest_path.read_text()) if manifest_path.exists() else None
        ),
    }
    for filename, payload in reports.items():
        path = evidence_dir / filename
        write_json(path, payload, overwrite=True)
        outputs.append(path)
    return outputs


def write_evidence_index(root: Path) -> Path:
    evidence_dir = root / "p0/evidence"
    index_path = evidence_dir / "index.json"
    entries = []
    for path in sorted(evidence_dir.glob("*")):
        if not path.is_file() or path in {index_path, evidence_dir / "README.md"}:
            continue
        entries.append(
            {
                "path": str(path.relative_to(root)),
                "sha256": sha256_file(path),
                "size_bytes": path.stat().st_size,
            }
        )
    write_json(index_path, {"artifacts": entries}, overwrite=True)
    return index_path
