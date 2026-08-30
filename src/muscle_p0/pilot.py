from __future__ import annotations

import mimetypes
import shutil
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, datetime
from pathlib import Path
from threading import Lock
from typing import Any, Literal, cast

from pydantic import BaseModel, ConfigDict, Field, model_validator

from .adapters import ModelAdapter
from .io import append_jsonl, load_jsonl, load_model, sha256_file, write_json, write_jsonl
from .models import (
    ArtifactRef,
    BenchmarkCondition,
    CandidateRecord,
    ModelCard,
    RunRecord,
    RunStatus,
    TaskType,
    TrajectoryRecord,
    canonical_json,
    content_id,
)


class PilotCase(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    run_id: str | None = None
    model_name: str
    condition_id: str
    seed: int
    batch_size: int = Field(ge=1)
    cache_mode: Literal["cold", "warm"]
    gpu_index: int = Field(default=0, ge=0)

    @model_validator(mode="after")
    def assign_id(self) -> PilotCase:
        expected = content_id("run", self.model_dump(exclude={"run_id"}, mode="json"))
        if self.run_id is not None and self.run_id != expected:
            raise ValueError(f"run_id mismatch; expected {expected}")
        object.__setattr__(self, "run_id", expected)
        return self


class PilotMatrix(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    models: tuple[str, ...] = ()
    task_types: tuple[TaskType, ...] = ()
    batch_sizes: tuple[int, ...] = (1, 4, 16)
    seeds: tuple[int, ...] = (11, 22, 33)
    cache_modes: tuple[str, ...] = ("cold", "warm")
    gpu_count: int = Field(default=1, ge=1)
    required_length_buckets: dict[str, tuple[int | str, ...]] = Field(default_factory=dict)
    purpose: str | None = None
    maximum_wall_hours: int | None = Field(default=None, ge=1)
    gate_use: str | None = None


def expand_matrix(
    cards: list[ModelCard],
    conditions: list[BenchmarkCondition],
    matrix: dict[str, Any],
) -> list[PilotCase]:
    parsed = PilotMatrix.model_validate(matrix)
    available_models = {card.model_name for card in cards}
    selected_models = set(parsed.models or available_models)
    unknown_models = sorted(selected_models - available_models)
    if unknown_models:
        raise ValueError(f"pilot matrix references unknown models: {unknown_models}")
    selected_tasks = {str(value) for value in parsed.task_types}
    unknown_tasks = sorted(selected_tasks - {task.value for task in TaskType})
    if unknown_tasks:
        raise ValueError(f"pilot matrix references unknown task types: {unknown_tasks}")
    seeds = parsed.seeds
    batches = parsed.batch_sizes
    if not set(parsed.cache_modes).issubset({"cold", "warm"}):
        raise ValueError(f"unsupported cache modes: {parsed.cache_modes}")
    cache_modes = tuple(
        cast(Literal["cold", "warm"], value) for value in parsed.cache_modes
    )
    gpu_count = parsed.gpu_count
    condition_by_id = {condition.condition_id: condition for condition in conditions}
    cases: list[PilotCase] = []
    for card in sorted(cards, key=lambda value: value.model_name):
        if card.model_name not in selected_models:
            continue
        for condition in conditions:
            if selected_tasks and str(condition.task_type) not in selected_tasks:
                continue
            if condition.task_type not in card.capability.task_types:
                continue
            for batch in batches:
                for seed in seeds:
                    for cache_mode in cache_modes:
                        cases.append(
                            PilotCase(
                                model_name=card.model_name,
                                condition_id=str(condition.condition_id),
                                seed=seed,
                                batch_size=batch,
                                cache_mode=cache_mode,
                                gpu_index=len(cases) % gpu_count,
                            )
                        )
    assert all(case.condition_id in condition_by_id for case in cases)
    return sorted(cases, key=lambda value: str(value.run_id))


def _artifact(path: Path) -> ArtifactRef:
    media_type = mimetypes.guess_type(path.name)[0] or "application/octet-stream"
    return ArtifactRef(
        uri=path.resolve().as_uri(),
        sha256=sha256_file(path),
        media_type=media_type,
        size_bytes=path.stat().st_size,
    )


def _attempt_dir(runs_dir: Path, run_id: str, retry_count: int) -> Path:
    return runs_dir / (run_id if retry_count == 0 else f"{run_id}-retry-{retry_count:03d}")


def execute_case(
    case: PilotCase,
    *,
    card: ModelCard,
    adapter: ModelAdapter,
    condition: BenchmarkCondition,
    runs_dir: Path,
    retry_count: int = 0,
) -> RunRecord:
    work_dir = _attempt_dir(runs_dir, str(case.run_id), retry_count)
    if work_dir.exists() and not (work_dir / "run_record.json").exists():
        interrupted_dir = runs_dir / "_interrupted"
        interrupted_dir.mkdir(parents=True, exist_ok=True)
        timestamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%S%fZ")
        work_dir.rename(interrupted_dir / f"{work_dir.name}-{timestamp}")
    started_at = datetime.now(UTC)
    started = time.monotonic()
    try:
        adapter.prepare(work_dir)
        result = adapter.infer(
            condition,
            batch_size=case.batch_size,
            seed=case.seed,
            cache_mode=case.cache_mode,
            gpu_index=case.gpu_index,
            work_dir=work_dir,
        )
    except Exception as exc:
        from .adapters import AdapterResult

        result = AdapterResult(
            status=RunStatus.FAILED,
            failure_class="adapter_exception",
            stderr_tail=repr(exc)[-4000:],
        )
    result_status = result.status
    failure_class = result.failure_class
    stderr_tail = result.stderr_tail
    finished_at = datetime.now(UTC)
    wall_seconds = max(0.0, time.monotonic() - started)
    artifact_paths = adapter.collect_artifacts(work_dir)
    artifact_refs = tuple(_artifact(path) for path in artifact_paths)
    artifact_by_name = {
        path.relative_to(work_dir).as_posix(): artifact
        for path, artifact in zip(artifact_paths, artifact_refs, strict=True)
    }
    config_hash = (
        __import__("hashlib")
        .sha256(
            canonical_json(
                {
                    "case": case,
                    "model_card": card.model_dump(
                        mode="json", exclude_none=True, exclude_computed_fields=True
                    ),
                    "adapter": adapter.spec.model_dump(mode="json"),
                }
            ).encode()
        )
        .hexdigest()
    )
    record = RunRecord(
        run_id=str(case.run_id),
        model_name=card.model_name,
        model_version=card.version,
        model_commit=card.commit,
        checkpoint_sha256=card.checkpoint_sha256,
        container_digest=adapter.spec.resolved_digest,
        training_data_cutoff=card.training_data_cutoff,
        license_snapshot_sha256=card.license.snapshot_sha256,
        condition_id=str(condition.condition_id),
        config_hash=config_hash,
        seed=case.seed,
        batch_size=case.batch_size,
        cache_mode=case.cache_mode,
        status=result_status,
        started_at=started_at,
        finished_at=finished_at,
        wall_seconds=wall_seconds,
        gpu_count=0 if result_status == RunStatus.NOT_APPLICABLE else 1,
        gpu_type=result.gpu_type,
        gpu_uuids=result.gpu_uuids,
        peak_vram_mb=result.peak_vram_mb,
        energy_wh=result.energy_wh,
        samples_attempted=result.samples_attempted,
        samples_succeeded=result.samples_succeeded,
        usable_labels=result.usable_labels,
        unique_successes=result.unique_successes,
        retry_count=retry_count,
        failure_class=failure_class,
        stderr_tail=stderr_tail,
        artifacts=artifact_refs,
    )
    candidate_records: list[CandidateRecord] = []
    for candidate in result.candidates:
        structure_artifact_id = None
        if candidate.structure_file is not None:
            structure_artifact = artifact_by_name.get(candidate.structure_file)
            if structure_artifact is None:
                raise ValueError(
                    f"adapter declared missing candidate artifact: {candidate.structure_file}"
                )
            structure_artifact_id = structure_artifact.artifact_id
        candidate_records.append(
            CandidateRecord(
                run_id=record.run_id,
                condition_id=record.condition_id,
                sequence=candidate.sequence,
                structure_artifact_id=structure_artifact_id,
                score_vector=candidate.score_vector,
                failure_tags=candidate.failure_tags,
                cluster_id=candidate.cluster_id,
                is_unique_success=candidate.is_unique_success,
            )
        )
    if candidate_records:
        write_jsonl(work_dir / "candidate_records.jsonl", candidate_records)
    trajectory_records: list[TrajectoryRecord] = []
    for relative_path in result.trajectory_files:
        artifact = artifact_by_name.get(relative_path)
        if artifact is None:
            raise ValueError(f"adapter declared missing trajectory artifact: {relative_path}")
        trajectory_records.append(
            TrajectoryRecord(
                run_id=record.run_id,
                condition_id=record.condition_id,
                state_count=result.trajectory_state_counts.get(relative_path, 1),
                artifact=artifact,
            )
        )
    if trajectory_records:
        write_jsonl(work_dir / "trajectory_records.jsonl", trajectory_records)
    # The record is the completion marker and is written only after every
    # per-attempt secondary ledger is durable.
    write_json(work_dir / "run_record.json", record)
    return record


def run_plan(
    cases: list[PilotCase],
    *,
    cards: dict[str, ModelCard],
    adapters: dict[str, ModelAdapter],
    conditions: dict[str, BenchmarkCondition],
    runs_dir: Path,
    ledger_path: Path,
    candidates_path: Path | None = None,
    trajectories_path: Path | None = None,
    resume: bool = False,
    max_retries: int = 2,
    workers: int = 1,
) -> list[RunRecord]:
    if max_retries < 0:
        raise ValueError("max_retries must be non-negative")
    if workers < 1:
        raise ValueError("workers must be at least one")
    missing_models = sorted({case.model_name for case in cases} - cards.keys())
    missing_adapters = sorted({case.model_name for case in cases} - adapters.keys())
    missing_conditions = sorted({case.condition_id for case in cases} - conditions.keys())
    if missing_models or missing_adapters or missing_conditions:
        raise ValueError(
            "pilot plan references missing inputs: "
            f"models={missing_models}, adapters={missing_adapters}, "
            f"conditions={missing_conditions}"
        )

    completed: set[str] = set()
    retry_by_run: dict[str, int] = {}
    latest_by_run: dict[str, RunRecord] = {}
    history: list[RunRecord] = []
    if ledger_path.exists():
        if not resume:
            raise FileExistsError(f"ledger already exists; use resume: {ledger_path}")
        history = [
            record
            for record in load_jsonl(ledger_path, RunRecord)
            if isinstance(record, RunRecord)
        ]
        seen_attempts: set[tuple[str, int]] = set()
        for record in history:
            attempt = (record.run_id, record.retry_count)
            if attempt in seen_attempts:
                raise ValueError(f"duplicate run attempt in ledger: {attempt}")
            seen_attempts.add(attempt)
            retry_by_run[record.run_id] = max(
                retry_by_run.get(record.run_id, 0), record.retry_count
            )
            previous = latest_by_run.get(record.run_id)
            if previous is None or record.retry_count > previous.retry_count:
                latest_by_run[record.run_id] = record
        completed = {
            run_id
            for run_id, record in latest_by_run.items()
            if record.status in {RunStatus.SUCCESS, RunStatus.NOT_APPLICABLE}
        }
    elif not resume:
        preexisting = [
            path
            for path in (candidates_path, trajectories_path)
            if path is not None and path.exists()
        ]
        if preexisting:
            raise FileExistsError(f"secondary ledgers already exist: {preexisting}")

    candidate_ids = (
        {
            str(record.candidate_id)
            for record in load_jsonl(candidates_path, CandidateRecord)
            if isinstance(record, CandidateRecord)
        }
        if candidates_path is not None and candidates_path.exists()
        else set()
    )
    trajectory_ids = (
        {
            str(record.trajectory_id)
            for record in load_jsonl(trajectories_path, TrajectoryRecord)
            if isinstance(record, TrajectoryRecord)
        }
        if trajectories_path is not None and trajectories_path.exists()
        else set()
    )

    def sync_secondary(attempt_dir: Path) -> None:
        per_run_candidates = attempt_dir / "candidate_records.jsonl"
        if candidates_path is not None and per_run_candidates.exists():
            for candidate in load_jsonl(per_run_candidates, CandidateRecord):
                if isinstance(candidate, CandidateRecord):
                    candidate_id = str(candidate.candidate_id)
                    if candidate_id not in candidate_ids:
                        append_jsonl(candidates_path, candidate)
                        candidate_ids.add(candidate_id)
        per_run_trajectories = attempt_dir / "trajectory_records.jsonl"
        if trajectories_path is not None and per_run_trajectories.exists():
            for trajectory in load_jsonl(per_run_trajectories, TrajectoryRecord):
                if isinstance(trajectory, TrajectoryRecord):
                    trajectory_id = str(trajectory.trajectory_id)
                    if trajectory_id not in trajectory_ids:
                        append_jsonl(trajectories_path, trajectory)
                        trajectory_ids.add(trajectory_id)

    pending: list[tuple[PilotCase, int]] = []
    for case in cases:
        if case.run_id in completed:
            completed_record = latest_by_run[str(case.run_id)]
            sync_secondary(
                _attempt_dir(runs_dir, completed_record.run_id, completed_record.retry_count)
            )
            continue
        retry_count = retry_by_run.get(str(case.run_id), -1) + 1
        if retry_count > max_retries:
            continue
        pending.append((case, retry_count))

    evidence_lock = Lock()

    def execute_group(group: list[tuple[PilotCase, int]]) -> list[RunRecord]:
        group_records: list[RunRecord] = []
        for case, retry_count in group:
            attempt_dir = _attempt_dir(runs_dir, str(case.run_id), retry_count)
            orphan_record_path = attempt_dir / "run_record.json"
            if orphan_record_path.exists():
                record = load_model(orphan_record_path, RunRecord)
                if (
                    record.run_id != case.run_id
                    or record.retry_count != retry_count
                    or record.model_name != case.model_name
                    or record.condition_id != case.condition_id
                ):
                    raise ValueError(
                        f"orphan run record does not match pilot case: {record.run_id}"
                    )
            else:
                record = execute_case(
                    case,
                    card=cards[case.model_name],
                    adapter=adapters[case.model_name],
                    condition=conditions[case.condition_id],
                    runs_dir=runs_dir,
                    retry_count=retry_count,
                )
            with evidence_lock:
                append_jsonl(ledger_path, record)
                sync_secondary(attempt_dir)
            group_records.append(record)
        return group_records

    if workers == 1 or len(pending) < 2:
        records = execute_group(pending)
    else:
        by_gpu: dict[int, list[tuple[PilotCase, int]]] = defaultdict(list)
        for item in pending:
            by_gpu[item[0].gpu_index].append(item)
        with ThreadPoolExecutor(max_workers=min(workers, len(by_gpu))) as executor:
            grouped_records = executor.map(execute_group, by_gpu.values())
            records = [record for group in grouped_records for record in group]
    return sorted(records, key=lambda record: (record.run_id, record.retry_count))


def clean_mock_run_directory(path: Path) -> None:
    """Test helper limited to an explicit run directory."""
    if path.exists() and path.name.startswith("run_"):
        shutil.rmtree(path)


def write_plan(path: Path, cases: list[PilotCase], *, overwrite: bool = False) -> None:
    write_jsonl(path, cases, overwrite=overwrite)


def read_plan(path: Path) -> list[PilotCase]:
    return [record for record in load_jsonl(path, PilotCase) if isinstance(record, PilotCase)]
