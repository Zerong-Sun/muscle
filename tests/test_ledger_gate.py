from __future__ import annotations

from datetime import UTC, datetime, timedelta
from pathlib import Path

import pytest

from muscle_p0 import benchmark
from muscle_p0.benchmark import freeze_benchmark
from muscle_p0.gate import evaluate_gate
from muscle_p0.io import sha256_file, write_json, write_jsonl
from muscle_p0.ledger import summarize_runs, write_ledger_outputs
from muscle_p0.models import (
    BenchmarkCondition,
    GateDecision,
    GateStatus,
    RunRecord,
    RunStatus,
    TaskType,
)


def run(
    model: str = "rfd3",
    gpu_type: str = "NVIDIA A100 80GB",
    gpu_uuids: tuple[str, ...] = ("GPU-0",),
) -> RunRecord:
    started = datetime(2026, 1, 1, tzinfo=UTC)
    return RunRecord(
        run_id=f"run-{model}",
        model_name=model,
        model_version="v1",
        condition_id="cond-1",
        config_hash="a" * 64,
        seed=11,
        batch_size=1,
        cache_mode="cold",
        status=RunStatus.SUCCESS,
        started_at=started,
        finished_at=started + timedelta(seconds=3600),
        wall_seconds=3600,
        gpu_count=1,
        gpu_type=gpu_type,
        gpu_uuids=gpu_uuids,
        samples_attempted=10,
        samples_succeeded=8,
        usable_labels=7,
        unique_successes=2,
    )


def test_ledger_math() -> None:
    summary = summarize_runs([run()])
    assert summary["total_gpu_hours"] == 1.0
    assert summary["total_unique_successes"] == 2
    assert summary["by_model"]["rfd3"]["usable_labels_per_gpu_hour"] == 7.0


def test_gpu_name_without_uuid_is_not_accepted_as_real_evidence() -> None:
    summary = summarize_runs([run(gpu_uuids=())])
    assert summary["real_run_count"] == 0
    assert summary["total_gpu_hours"] == 0


def test_parquet_round_trip(tmp_path: Path) -> None:
    runs_path = tmp_path / "runs.jsonl"
    write_jsonl(runs_path, [run()])
    summary = write_ledger_outputs(
        runs_path,
        tmp_path / "summary.json",
        tmp_path / "runs.parquet",
    )
    assert summary["run_count"] == 1
    assert (tmp_path / "runs.parquet").exists()


def test_current_gate_does_not_accept_mock_or_missing_cloud_evidence(tmp_path: Path) -> None:
    runs_path = tmp_path / "runs.jsonl"
    write_jsonl(runs_path, [run(gpu_type="MOCK-GPU")])
    decision = evaluate_gate(
        cards_dir=Path("p0/model_cards"),
        split_manifest_path=tmp_path / "missing-split.json",
        runs_path=runs_path,
        trajectories_path=tmp_path / "missing-trajectories.jsonl",
        ledger_summary_path=tmp_path / "missing-ledger.json",
    )
    assert decision.status == GateStatus.NEEDS_REVIEW
    gpu_check = next(check for check in decision.checks if check.name == "gpu_smoke")
    assert gpu_check.observed["successful_models"] == []


def test_gate_fails_when_known_benchmark_source_count_is_below_500(tmp_path: Path) -> None:
    source_report = tmp_path / "source-report.json"
    write_json(source_report, {"condition_count": 74})
    decision = evaluate_gate(
        cards_dir=Path("p0/model_cards"),
        split_manifest_path=tmp_path / "missing-split.json",
        runs_path=tmp_path / "missing-runs.jsonl",
        trajectories_path=tmp_path / "missing-trajectories.jsonl",
        ledger_summary_path=tmp_path / "missing-ledger.json",
        benchmark_source_report_path=source_report,
    )
    assert decision.status == GateStatus.FAIL
    benchmark_check = next(check for check in decision.checks if check.name == "benchmark_v1")
    assert benchmark_check.status.value == "fail"


def test_gate_rejects_stale_cost_ledger(tmp_path: Path) -> None:
    runs_path = tmp_path / "runs.jsonl"
    ledger_path = tmp_path / "ledger.json"
    records = [run()]
    write_jsonl(runs_path, records)
    stale = summarize_runs(records)
    stale["total_unique_successes"] = 999
    write_json(ledger_path, stale)
    decision = evaluate_gate(
        cards_dir=Path("p0/model_cards"),
        split_manifest_path=tmp_path / "missing-split.json",
        runs_path=runs_path,
        trajectories_path=tmp_path / "missing-trajectories.jsonl",
        ledger_summary_path=ledger_path,
    )
    cost_check = next(check for check in decision.checks if check.name == "cost_ledger")
    assert cost_check.status.value == "fail"


def test_gate_audits_public_benchmark_bytes_not_only_manifest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def fake_seal(
        holdout: list[BenchmarkCondition], output_path: Path, recipient: str
    ) -> str:
        del holdout, recipient
        output_path.write_bytes(b"encrypted")
        return sha256_file(output_path)

    monkeypatch.setattr(benchmark, "seal_holdout", fake_seal)
    conditions = [
        BenchmarkCondition(
            task_type=TaskType.PROTEIN_BINDER,
            source_name="fixture",
            source_version="v1",
            source_uri="local://fixture",
            target_id=f"target-{index}",
            target_family=f"family-{index}",
            length=100,
            primary_metric="unique_success",
        )
        for index in range(500)
    ]
    public = tmp_path / "public.jsonl"
    manifest = tmp_path / "manifest.json"
    freeze_benchmark(
        conditions,
        public_output=public,
        manifest_output=manifest,
        sealed_holdout_output=tmp_path / "holdout.age",
        holdout_ciphertext_uri="cos://private/holdout.age",
        age_recipient="age1fixture",
        source_snapshots={"fixture": "a" * 40},
    )

    def decision() -> GateDecision:
        return evaluate_gate(
            cards_dir=Path("p0/model_cards"),
            specs_dir=Path("p0/adapters"),
            split_manifest_path=manifest,
            public_benchmark_path=public,
            runs_path=tmp_path / "missing-runs.jsonl",
            trajectories_path=tmp_path / "missing-trajectories.jsonl",
            ledger_summary_path=tmp_path / "missing-ledger.json",
        )

    first = decision()
    first_check = next(check for check in first.checks if check.name == "benchmark_v1")
    assert first_check.status.value == "pass"
    public.write_text(public.read_text() + "\n")
    second = decision()
    second_check = next(check for check in second.checks if check.name == "benchmark_v1")
    assert second_check.status.value == "fail"
