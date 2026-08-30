from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Any

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

from .io import load_jsonl, write_json
from .models import CostEvent, RunRecord, RunStatus, is_real_gpu_run


def summarize_runs(runs: list[RunRecord], costs: list[CostEvent] | None = None) -> dict[str, Any]:
    by_model: dict[str, dict[str, float | int]] = defaultdict(
        lambda: {
            "runs": 0,
            "real_runs": 0,
            "mock_runs": 0,
            "successful_runs": 0,
            "failed_runs": 0,
            "gpu_hours": 0.0,
            "wall_seconds": 0.0,
            "retries": 0,
            "samples_attempted": 0,
            "samples_succeeded": 0,
            "usable_labels": 0,
            "unique_successes": 0,
            "mock_usable_labels": 0,
            "mock_unique_successes": 0,
        }
    )
    max_retry_by_run: dict[str, int] = {}
    model_by_run: dict[str, str] = {}
    for run in runs:
        bucket = by_model[run.model_name]
        is_real = is_real_gpu_run(run)
        bucket["runs"] += 1
        bucket["real_runs"] += int(is_real)
        bucket["mock_runs"] += int(run.gpu_type == "MOCK-GPU")
        bucket["successful_runs"] += int(run.status == RunStatus.SUCCESS)
        bucket["failed_runs"] += int(run.status == RunStatus.FAILED)
        bucket["gpu_hours"] += run.gpu_hours if is_real else 0.0
        bucket["wall_seconds"] += run.wall_seconds if is_real else 0.0
        max_retry_by_run[run.run_id] = max(
            max_retry_by_run.get(run.run_id, 0), run.retry_count
        )
        model_by_run[run.run_id] = run.model_name
        bucket["samples_attempted"] += run.samples_attempted if is_real else 0
        bucket["samples_succeeded"] += run.samples_succeeded if is_real else 0
        bucket["usable_labels"] += run.usable_labels if is_real else 0
        bucket["unique_successes"] += run.unique_successes if is_real else 0
        bucket["mock_usable_labels"] += run.usable_labels if not is_real else 0
        bucket["mock_unique_successes"] += run.unique_successes if not is_real else 0
    for run_id, retry_count in max_retry_by_run.items():
        by_model[model_by_run[run_id]]["retries"] += retry_count
    for bucket in by_model.values():
        gpu_hours = float(bucket["gpu_hours"])
        bucket["usable_labels_per_gpu_hour"] = (
            float(bucket["usable_labels"]) / gpu_hours if gpu_hours else 0.0
        )
        bucket["unique_success_per_gpu_hour"] = (
            float(bucket["unique_successes"]) / gpu_hours if gpu_hours else 0.0
        )
    amounts: dict[str, float] = defaultdict(float)
    for event in costs or []:
        if event.amount is not None:
            amounts[event.currency or "UNSPECIFIED"] += event.amount
    return {
        "run_count": len(runs),
        "real_run_count": sum(is_real_gpu_run(run) for run in runs),
        "mock_run_count": sum(run.gpu_type == "MOCK-GPU" for run in runs),
        "model_count": len(by_model),
        "total_gpu_hours": sum(
            run.gpu_hours for run in runs if is_real_gpu_run(run)
        ),
        "total_wall_seconds": sum(
            run.wall_seconds for run in runs if is_real_gpu_run(run)
        ),
        "total_retries": sum(max_retry_by_run.values()),
        "total_unique_successes": sum(
            run.unique_successes for run in runs if is_real_gpu_run(run)
        ),
        "by_model": dict(sorted(by_model.items())),
        "amounts_by_currency": dict(sorted(amounts.items())),
        "note": "MOCK-GPU runs validate orchestration only and are excluded from Gate totals.",
    }


def write_ledger_outputs(
    runs_path: Path,
    summary_path: Path,
    parquet_path: Path,
    costs_path: Path | None = None,
) -> dict[str, Any]:
    runs = [record for record in load_jsonl(runs_path, RunRecord) if isinstance(record, RunRecord)]
    costs = (
        [record for record in load_jsonl(costs_path, CostEvent) if isinstance(record, CostEvent)]
        if costs_path and costs_path.exists()
        else []
    )
    summary = summarize_runs(runs, costs)
    write_json(summary_path, summary, overwrite=True)
    rows = [run.model_dump(mode="json", exclude={"artifacts"}) for run in runs]
    table = pa.Table.from_pylist(rows) if rows else pa.table({"run_id": pa.array([], pa.string())})
    parquet_path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(table, parquet_path)
    with duckdb.connect() as connection:
        row = connection.execute(
            "SELECT count(*) FROM read_parquet(?)", [str(parquet_path)]
        ).fetchone()
    if row is None:
        raise RuntimeError("DuckDB did not return a Parquet row count")
    count = row[0]
    if count != len(runs):
        raise RuntimeError("Parquet round-trip row count mismatch")
    return summary
