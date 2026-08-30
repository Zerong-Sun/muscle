from __future__ import annotations

import subprocess
from datetime import UTC, datetime
from pathlib import Path

import pytest

from muscle_p0 import adapters as adapter_module
from muscle_p0.adapters import (
    AdapterSpec,
    CommandAdapter,
    MockAdapter,
    adapter_doctor,
    classify_failure,
    load_adapter_spec,
)
from muscle_p0.io import load_jsonl, write_jsonl
from muscle_p0.models import (
    BenchmarkCondition,
    CandidateRecord,
    RunRecord,
    RunStatus,
    TaskType,
    TrajectoryRecord,
)
from muscle_p0.pilot import PilotCase, execute_case, expand_matrix, run_plan
from muscle_p0.registry import load_cards

MODEL_NAMES = (
    "proteina-complexa",
    "rfd3",
    "dplm2-650m",
    "ligandmpnn",
    "bioemu-v1.2",
    "protenix-v2",
    "chai-1",
)


def test_failure_classification() -> None:
    assert classify_failure("CUDA out of memory") == "oom"
    assert classify_failure("No space left on device") == "storage_exhausted"
    assert classify_failure("unknown") == "process_error"


@pytest.mark.parametrize("model_name", MODEL_NAMES)
def test_all_seven_adapter_fixtures_normalize_and_report_unsupported_batch(
    model_name: str, tmp_path: Path
) -> None:
    card = next(
        card for card in load_cards(Path("p0/model_cards")) if card.model_name == model_name
    )
    adapter = MockAdapter(card, load_adapter_spec(Path(f"p0/adapters/{model_name}.yaml")))
    condition = BenchmarkCondition(
        task_type=card.capability.task_types[0],
        source_name="fixture",
        source_version="v1",
        source_uri="local://fixture",
        target_id=f"{model_name}-target",
        target_family=f"{model_name}-family",
        length=max(1, card.capability.supported_length_min or 100),
        primary_metric="valid_output",
    )
    supported_dir = tmp_path / model_name / "supported"
    adapter.prepare(supported_dir)
    supported = adapter.infer(
        condition,
        batch_size=card.capability.batch_sizes[0],
        seed=11,
        cache_mode="cold",
        gpu_index=0,
        work_dir=supported_dir,
    )
    assert supported.status == RunStatus.SUCCESS
    unsupported_dir = tmp_path / model_name / "unsupported"
    adapter.prepare(unsupported_dir)
    unsupported = adapter.infer(
        condition,
        batch_size=max(card.capability.batch_sizes) + 1,
        seed=11,
        cache_mode="cold",
        gpu_index=0,
        work_dir=unsupported_dir,
    )
    assert unsupported.status == RunStatus.NOT_APPLICABLE


def test_adapter_doctor_detects_model_card_digest_mismatch() -> None:
    card = next(card for card in load_cards(Path("p0/model_cards")) if card.model_name == "rfd3")
    card = card.model_copy(update={"container_digest": f"sha256:{'a' * 64}"})
    spec = AdapterSpec(
        model_name="rfd3",
        image="example/rfd3:fixed",
        image_digest=f"sha256:{'b' * 64}",
    )
    report = adapter_doctor(card, spec)
    assert "adapter image digest does not match model card" in report["issues"]


def test_mock_adapter_produces_auditable_run(tmp_path: Path) -> None:
    card = next(card for card in load_cards(Path("p0/model_cards")) if card.model_name == "rfd3")
    condition = BenchmarkCondition(
        task_type=TaskType.MONOMER,
        source_name="fixture",
        source_version="v1",
        source_uri="local://fixture",
        target_id="target",
        target_family="family",
        length=100,
        primary_metric="valid_output",
    )
    spec = AdapterSpec(model_name="rfd3", image="mock://rfd3")
    adapter = MockAdapter(card, spec)
    case = PilotCase(
        model_name="rfd3",
        condition_id=str(condition.condition_id),
        seed=11,
        batch_size=1,
        cache_mode="cold",
    )
    record = execute_case(
        case,
        card=card,
        adapter=adapter,
        condition=condition,
        runs_dir=tmp_path,
    )
    assert record.status == RunStatus.SUCCESS
    assert record.gpu_type == "MOCK-GPU"
    assert record.artifacts
    loaded = RunRecord.model_validate_json(
        (tmp_path / str(case.run_id) / "run_record.json").read_text()
    )
    assert loaded.run_id == case.run_id
    candidates = load_jsonl(
        tmp_path / str(case.run_id) / "candidate_records.jsonl", CandidateRecord
    )
    assert len(candidates) == 1
    assert str(candidates[0].candidate_id).startswith("candidate_")
    trajectories = load_jsonl(
        tmp_path / str(case.run_id) / "trajectory_records.jsonl", TrajectoryRecord
    )
    assert len(trajectories) == 1
    assert str(trajectories[0].trajectory_id).startswith("trajectory_")


def test_unsupported_batch_is_not_a_failure(tmp_path: Path) -> None:
    card = next(card for card in load_cards(Path("p0/model_cards")) if card.model_name == "rfd3")
    condition = BenchmarkCondition(
        task_type=TaskType.MONOMER,
        source_name="fixture",
        source_version="v1",
        source_uri="local://fixture",
        target_id="target",
        target_family="family",
        length=100,
        primary_metric="valid_output",
    )
    adapter = MockAdapter(card, AdapterSpec(model_name="rfd3", image="mock://rfd3"))
    adapter.prepare(tmp_path / "work")
    result = adapter.infer(
        condition,
        batch_size=2,
        seed=1,
        cache_mode="cold",
        gpu_index=0,
        work_dir=tmp_path / "work",
    )
    assert result.status == RunStatus.NOT_APPLICABLE
    assert result.failure_class is None


def test_judge_runtime_rejects_training_use() -> None:
    card = next(
        card for card in load_cards(Path("p0/model_cards")) if card.model_name == "chai-1"
    )
    adapter = MockAdapter(card, AdapterSpec(model_name="chai-1", image="mock://chai-1"))
    with pytest.raises(PermissionError, match="cannot be used for training"):
        adapter.authorize("training")


def test_resume_retries_failed_run_without_overwriting_evidence(tmp_path: Path) -> None:
    card = next(card for card in load_cards(Path("p0/model_cards")) if card.model_name == "rfd3")
    condition = BenchmarkCondition(
        task_type=TaskType.MONOMER,
        source_name="fixture",
        source_version="v1",
        source_uri="local://fixture",
        target_id="retry-target",
        target_family="retry-family",
        length=100,
        primary_metric="valid_output",
    )
    case = PilotCase(
        model_name="rfd3",
        condition_id=str(condition.condition_id),
        seed=11,
        batch_size=1,
        cache_mode="cold",
    )
    failed = RunRecord(
        run_id=str(case.run_id),
        model_name="rfd3",
        model_version=card.version,
        condition_id=str(condition.condition_id),
        config_hash="a" * 64,
        seed=11,
        batch_size=1,
        cache_mode="cold",
        status=RunStatus.FAILED,
        started_at=datetime.now(UTC),
        finished_at=datetime.now(UTC),
        wall_seconds=0,
        gpu_count=1,
        failure_class="interrupted",
    )
    ledger = tmp_path / "runs.jsonl"
    candidates = tmp_path / "candidates.jsonl"
    trajectories = tmp_path / "trajectories.jsonl"
    write_jsonl(ledger, [failed])
    records = run_plan(
        [case],
        cards={"rfd3": card},
        adapters={
            "rfd3": MockAdapter(card, AdapterSpec(model_name="rfd3", image="mock://rfd3"))
        },
        conditions={str(condition.condition_id): condition},
        runs_dir=tmp_path / "run-artifacts",
        ledger_path=ledger,
        candidates_path=candidates,
        trajectories_path=trajectories,
        resume=True,
    )
    assert len(records) == 1
    assert records[0].retry_count == 1
    assert (tmp_path / "run-artifacts" / f"{case.run_id}-retry-001").exists()
    assert len(load_jsonl(candidates, CandidateRecord)) == 1
    assert len(load_jsonl(trajectories, TrajectoryRecord)) == 1
    repeated = run_plan(
        [case],
        cards={"rfd3": card},
        adapters={
            "rfd3": MockAdapter(card, AdapterSpec(model_name="rfd3", image="mock://rfd3"))
        },
        conditions={str(condition.condition_id): condition},
        runs_dir=tmp_path / "run-artifacts",
        ledger_path=ledger,
        candidates_path=candidates,
        trajectories_path=trajectories,
        resume=True,
    )
    assert repeated == []
    assert len(load_jsonl(candidates, CandidateRecord)) == 1
    assert len(load_jsonl(trajectories, TrajectoryRecord)) == 1


def test_resume_adopts_complete_orphan_attempt(tmp_path: Path) -> None:
    card = next(card for card in load_cards(Path("p0/model_cards")) if card.model_name == "rfd3")
    condition = BenchmarkCondition(
        task_type=TaskType.MONOMER,
        source_name="fixture",
        source_version="v1",
        source_uri="local://fixture",
        target_id="orphan-target",
        target_family="orphan-family",
        length=100,
        primary_metric="valid_output",
    )
    case = PilotCase(
        model_name="rfd3",
        condition_id=str(condition.condition_id),
        seed=11,
        batch_size=1,
        cache_mode="cold",
    )
    adapter = MockAdapter(card, AdapterSpec(model_name="rfd3", image="mock://rfd3"))
    orphan = execute_case(
        case,
        card=card,
        adapter=adapter,
        condition=condition,
        runs_dir=tmp_path / "run-artifacts",
    )
    ledger = tmp_path / "runs.jsonl"
    candidates = tmp_path / "candidates.jsonl"
    trajectories = tmp_path / "trajectories.jsonl"
    adopted = run_plan(
        [case],
        cards={"rfd3": card},
        adapters={"rfd3": adapter},
        conditions={str(condition.condition_id): condition},
        runs_dir=tmp_path / "run-artifacts",
        ledger_path=ledger,
        candidates_path=candidates,
        trajectories_path=trajectories,
        resume=True,
    )
    assert adopted == [orphan]
    assert len(load_jsonl(ledger, RunRecord)) == 1
    assert len(load_jsonl(candidates, CandidateRecord)) == 1
    assert len(load_jsonl(trajectories, TrajectoryRecord)) == 1


def test_command_adapter_classifies_corrupt_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    card = next(card for card in load_cards(Path("p0/model_cards")) if card.model_name == "rfd3")
    condition = BenchmarkCondition(
        task_type=TaskType.MONOMER,
        source_name="fixture",
        source_version="v1",
        source_uri="local://fixture",
        target_id="command-target",
        target_family="command-family",
        length=100,
        primary_metric="valid_output",
    )
    spec = AdapterSpec(
        model_name="rfd3", image="example/rfd3:fixed", image_digest=f"sha256:{'a' * 64}"
    )
    adapter = CommandAdapter(card, spec)
    work_dir = tmp_path / "work"
    adapter.prepare(work_dir)
    monkeypatch.setattr(
        adapter_module, "query_gpu_metadata", lambda gpu_index: ("NVIDIA H20", ("GPU-1",))
    )

    def fake_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        del kwargs
        (work_dir / "result.json").write_text("{broken-json\n")
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(adapter_module.subprocess, "run", fake_run)
    result = adapter.infer(
        condition,
        batch_size=1,
        seed=11,
        cache_mode="cold",
        gpu_index=0,
        work_dir=work_dir,
    )
    assert result.status == RunStatus.FAILED
    assert result.failure_class == "corrupt_output"
    assert result.gpu_uuids == ("GPU-1",)
    assert "dedup_key" not in (work_dir / "input.json").read_text()


def test_command_adapter_requires_declared_secret_environment(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    card = next(card for card in load_cards(Path("p0/model_cards")) if card.model_name == "rfd3")
    condition = BenchmarkCondition(
        task_type=TaskType.MONOMER,
        source_name="fixture",
        source_version="v1",
        source_uri="local://fixture",
        target_id="secret-target",
        target_family="secret-family",
        length=100,
        primary_metric="valid_output",
    )
    secret_name = "MUSCLE_TEST_MISSING_SECRET"
    monkeypatch.delenv(secret_name, raising=False)
    monkeypatch.setattr(adapter_module, "query_gpu_metadata", lambda gpu_index: (None, ()))
    adapter = CommandAdapter(
        card,
        AdapterSpec(
            model_name="rfd3",
            image="example/rfd3:fixed",
            image_digest=f"sha256:{'a' * 64}",
            environment_from_host=(secret_name,),
        ),
    )
    work_dir = tmp_path / "work"
    adapter.prepare(work_dir)
    result = adapter.infer(
        condition,
        batch_size=1,
        seed=11,
        cache_mode="cold",
        gpu_index=0,
        work_dir=work_dir,
    )
    assert result.failure_class == "missing_secret_environment"


def test_run_plan_executes_distinct_gpu_queues_with_multiple_workers(tmp_path: Path) -> None:
    card = next(card for card in load_cards(Path("p0/model_cards")) if card.model_name == "rfd3")
    conditions = [
        BenchmarkCondition(
            task_type=TaskType.MONOMER,
            source_name="fixture",
            source_version="v1",
            source_uri="local://fixture",
            target_id=f"parallel-{index}",
            target_family=f"parallel-family-{index}",
            length=100,
            primary_metric="valid_output",
        )
        for index in range(2)
    ]
    cases = [
        PilotCase(
            model_name="rfd3",
            condition_id=str(condition.condition_id),
            seed=11,
            batch_size=1,
            cache_mode="cold",
            gpu_index=index,
        )
        for index, condition in enumerate(conditions)
    ]
    records = run_plan(
        cases,
        cards={"rfd3": card},
        adapters={
            "rfd3": MockAdapter(card, AdapterSpec(model_name="rfd3", image="mock://rfd3"))
        },
        conditions={str(condition.condition_id): condition for condition in conditions},
        runs_dir=tmp_path / "runs",
        ledger_path=tmp_path / "runs.jsonl",
        candidates_path=tmp_path / "candidates.jsonl",
        trajectories_path=tmp_path / "trajectories.jsonl",
        workers=2,
    )
    assert len(records) == 2
    assert {case.gpu_index for case in cases} == {0, 1}


def test_pilot_matrix_rejects_unknown_model_and_cache_mode() -> None:
    cards = load_cards(Path("p0/model_cards"))
    with pytest.raises(ValueError, match="unknown models"):
        expand_matrix(cards, [], {"models": ["typo-model"]})
    with pytest.raises(ValueError, match="cache modes"):
        expand_matrix(cards, [], {"cache_modes": ["lukewarm"]})
