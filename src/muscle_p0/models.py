from __future__ import annotations

import hashlib
import json
from datetime import UTC, date, datetime
from enum import StrEnum
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, computed_field, model_validator


def utc_now() -> datetime:
    return datetime.now(UTC)


def _jsonable(value: Any) -> Any:
    if isinstance(value, BaseModel):
        return {
            key: _jsonable(item)
            for key, item in value.model_dump(
                mode="python", exclude_none=True, exclude_computed_fields=True
            ).items()
        }
    if isinstance(value, StrEnum):
        return value.value
    if isinstance(value, (datetime, date)):
        return value.isoformat()
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items() if item is not None}
    if isinstance(value, (list, tuple, set)):
        return [_jsonable(item) for item in value]
    return value


def canonical_json(value: Any) -> str:
    value = _jsonable(value)
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def content_id(prefix: str, value: Any, length: int = 20) -> str:
    digest = hashlib.sha256(canonical_json(value).encode()).hexdigest()[:length]
    return f"{prefix}_{digest}"


class FrozenModel(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class ModelRole(StrEnum):
    TEACHER = "teacher"
    BASELINE = "baseline"
    JUDGE = "judge"


class AccessTier(StrEnum):
    COMMERCIAL = "commercial"
    RESEARCH_ONLY = "research_only"
    QUARANTINE = "quarantine"


class TaskType(StrEnum):
    MONOMER = "monomer"
    COMPLEX = "complex"
    PROTEIN_BINDER = "protein_binder"
    MOTIF_SCAFFOLDING = "motif_scaffolding"
    LIGAND_SMOKE = "ligand_smoke"
    INVERSE_FOLDING = "inverse_folding"
    DYNAMICS = "dynamics"


class OutputType(StrEnum):
    STRUCTURE = "structure"
    SEQUENCE = "sequence"
    TRAJECTORY = "trajectory"
    LOGITS = "logits"
    EMBEDDING = "embedding"
    ENSEMBLE = "ensemble"
    SCORE = "score"
    CONFIDENCE = "confidence"


class RunStatus(StrEnum):
    PLANNED = "planned"
    SUCCESS = "success"
    FAILED = "failed"
    NOT_APPLICABLE = "not_applicable"


class GateStatus(StrEnum):
    PASS = "pass"
    FAIL = "fail"
    NEEDS_REVIEW = "needs_review"


class CheckStatus(StrEnum):
    PASS = "pass"
    FAIL = "fail"
    NEEDS_REVIEW = "needs_review"


class LicenseGrant(FrozenModel):
    code_license: str | None = None
    weight_license: str | None = None
    data_license: str | None = None
    output_terms: str | None = None
    inference_allowed: bool | None = None
    output_training_allowed: bool | None = None
    derivative_model_allowed: bool | None = None
    commercial_use_allowed: bool | None = None
    snapshot_uri: str | None = None
    snapshot_sha256: str | None = Field(default=None, pattern=r"^[0-9a-f]{64}$")
    reviewed_at: datetime | None = None
    reviewer: str | None = None

    @computed_field
    @property
    def training_eligible(self) -> bool:
        return bool(self.inference_allowed and self.output_training_allowed)


class Capability(FrozenModel):
    task_types: tuple[TaskType, ...]
    outputs: tuple[OutputType, ...]
    batch_sizes: tuple[int, ...] = (1,)
    supports_trajectory: bool = False
    supported_length_min: int | None = Field(default=None, ge=1)
    supported_length_max: int | None = Field(default=None, ge=1)
    chemistry_range: tuple[str, ...] = ()

    @model_validator(mode="after")
    def validate_length_range(self) -> Capability:
        if (
            self.supported_length_min is not None
            and self.supported_length_max is not None
            and self.supported_length_min > self.supported_length_max
        ):
            raise ValueError("supported_length_min exceeds supported_length_max")
        return self


class ModelCard(FrozenModel):
    schema_version: Literal["1.0"] = "1.0"
    model_name: str = Field(min_length=1)
    role: ModelRole
    version: str = Field(min_length=1)
    repository: str
    commit: str | None = Field(default=None, pattern=r"^[0-9a-f]{40}$")
    checkpoint_uri: str | None = None
    checkpoint_sha256: str | None = Field(default=None, pattern=r"^[0-9a-f]{64}$")
    container_digest: str | None = Field(
        default=None, pattern=r"^sha256:[0-9a-f]{64}$"
    )
    training_data_cutoff: str | None = Field(
        default=None,
        pattern=r"^\d{4}-\d{2}-\d{2}$",
        description="Latest included training-data date in ISO-8601 YYYY-MM-DD form.",
    )
    access_tier: AccessTier
    license: LicenseGrant
    capability: Capability
    trajectory_or_logits_available: bool
    known_failure_slices: tuple[str, ...] = ()
    notes: str | None = None

    @model_validator(mode="after")
    def enforce_judge_isolation(self) -> ModelCard:
        if self.role == ModelRole.JUDGE and self.license.output_training_allowed:
            raise ValueError(
                "judge cards must not authorize outputs for this project's training view"
            )
        if self.role == ModelRole.TEACHER and self.access_tier == AccessTier.QUARANTINE:
            raise ValueError("quarantined model cannot be registered as teacher")
        return self

    @computed_field
    @property
    def complete_for_gate(self) -> bool:
        required = (
            self.commit,
            self.checkpoint_sha256,
            self.container_digest,
            self.training_data_cutoff,
            self.license.snapshot_uri,
            self.license.snapshot_sha256,
            self.license.reviewed_at,
            self.license.reviewer,
        )
        return all(required)

    @computed_field
    @property
    def eligible_for_training_view(self) -> bool:
        return (
            self.role == ModelRole.TEACHER
            and self.access_tier != AccessTier.QUARANTINE
            and self.license.training_eligible
            and self.license.snapshot_sha256 is not None
            and self.license.reviewed_at is not None
            and self.license.reviewer is not None
        )


class BenchmarkCondition(FrozenModel):
    schema_version: Literal["1.0"] = "1.0"
    condition_id: str | None = None
    task_type: TaskType
    source_name: str
    source_version: str
    source_uri: str
    source_date: str | None = None
    source_license: str | None = None
    target_id: str
    target_family: str
    release_date: str | None = Field(default=None, pattern=r"^\d{4}-\d{2}-\d{2}$")
    sequence_identity_cluster: str | None = None
    structure_cluster: str | None = None
    length: int | None = Field(default=None, ge=1)
    partner_length: int | None = Field(default=None, ge=1)
    hotspot_residues: tuple[str, ...] = ()
    motif_residues: tuple[str, ...] = ()
    chemistry: tuple[str, ...] = ()
    constraints: dict[str, Any] = Field(default_factory=dict)
    primary_metric: str

    @model_validator(mode="after")
    def assign_and_check_id(self) -> BenchmarkCondition:
        payload = self.model_dump(
            exclude={"condition_id"}, mode="json", exclude_computed_fields=True
        )
        expected = content_id("cond", payload)
        if self.condition_id is not None and self.condition_id != expected:
            raise ValueError(f"condition_id is not content-derived; expected {expected}")
        object.__setattr__(self, "condition_id", expected)
        return self

    @computed_field
    @property
    def dedup_key(self) -> str:
        return content_id(
            "dedup",
            {
                "task_type": self.task_type,
                "target_id": self.target_id,
                "target_family": self.target_family,
                "length": self.length,
                "partner_length": self.partner_length,
                "hotspots": self.hotspot_residues,
                "motif": self.motif_residues,
                "constraints": self.constraints,
            },
        )


class SplitManifest(FrozenModel):
    schema_version: Literal["1.0"] = "1.0"
    benchmark_name: str
    version: str
    created_at: datetime = Field(default_factory=utc_now)
    public_count: int = Field(ge=0)
    holdout_count: int = Field(ge=0)
    total_count: int = Field(ge=0)
    public_sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    holdout_sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    holdout_ciphertext_sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    holdout_ciphertext_uri: str
    split_strategy: str
    latest_training_cutoff: str | None = Field(
        default=None, pattern=r"^\d{4}-\d{2}-\d{2}$"
    )
    source_snapshots: dict[str, str] = Field(default_factory=dict)
    snapshot_hash: str = Field(pattern=r"^[0-9a-f]{64}$")

    @model_validator(mode="after")
    def validate_counts(self) -> SplitManifest:
        if self.public_count + self.holdout_count != self.total_count:
            raise ValueError("public_count + holdout_count must equal total_count")
        return self


class ArtifactRef(FrozenModel):
    artifact_id: str | None = None
    uri: str
    sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    media_type: str
    size_bytes: int = Field(ge=0)
    created_at: datetime = Field(default_factory=utc_now)

    @model_validator(mode="after")
    def assign_id(self) -> ArtifactRef:
        expected = content_id("artifact", {"sha256": self.sha256, "uri": self.uri})
        if self.artifact_id is not None and self.artifact_id != expected:
            raise ValueError(f"artifact_id mismatch; expected {expected}")
        object.__setattr__(self, "artifact_id", expected)
        return self


class RunRecord(FrozenModel):
    schema_version: Literal["1.0"] = "1.0"
    run_id: str
    model_name: str
    model_version: str
    model_commit: str | None = Field(default=None, pattern=r"^[0-9a-f]{40}$")
    checkpoint_sha256: str | None = Field(default=None, pattern=r"^[0-9a-f]{64}$")
    container_digest: str | None = Field(
        default=None, pattern=r"^sha256:[0-9a-f]{64}$"
    )
    training_data_cutoff: str | None = Field(
        default=None, pattern=r"^\d{4}-\d{2}-\d{2}$"
    )
    license_snapshot_sha256: str | None = Field(
        default=None, pattern=r"^[0-9a-f]{64}$"
    )
    condition_id: str
    config_hash: str = Field(pattern=r"^[0-9a-f]{64}$")
    seed: int
    batch_size: int = Field(ge=1)
    cache_mode: Literal["cold", "warm"]
    status: RunStatus
    started_at: datetime
    finished_at: datetime
    wall_seconds: float = Field(ge=0)
    gpu_count: int = Field(ge=0)
    gpu_type: str | None = None
    gpu_uuids: tuple[str, ...] = ()
    peak_vram_mb: float | None = Field(default=None, ge=0)
    energy_wh: float | None = Field(default=None, ge=0)
    samples_attempted: int = Field(default=0, ge=0)
    samples_succeeded: int = Field(default=0, ge=0)
    usable_labels: int = Field(default=0, ge=0)
    unique_successes: int = Field(default=0, ge=0)
    retry_count: int = Field(default=0, ge=0)
    failure_class: str | None = None
    stderr_tail: str | None = None
    artifacts: tuple[ArtifactRef, ...] = ()

    @model_validator(mode="after")
    def validate_run(self) -> RunRecord:
        if self.finished_at < self.started_at:
            raise ValueError("finished_at precedes started_at")
        if self.samples_succeeded > self.samples_attempted:
            raise ValueError("samples_succeeded exceeds samples_attempted")
        if self.unique_successes > self.samples_succeeded:
            raise ValueError("unique_successes exceeds samples_succeeded")
        if self.status == RunStatus.FAILED and not self.failure_class:
            raise ValueError("failed run requires failure_class")
        if self.status == RunStatus.SUCCESS and self.failure_class:
            raise ValueError("successful run cannot have failure_class")
        if self.status == RunStatus.NOT_APPLICABLE and self.failure_class:
            raise ValueError("not_applicable is not a failure")
        if self.status == RunStatus.NOT_APPLICABLE and any(
            (self.samples_attempted, self.samples_succeeded, self.unique_successes)
        ):
            raise ValueError("not_applicable run cannot report samples")
        return self

    @computed_field
    @property
    def gpu_hours(self) -> float:
        return self.wall_seconds * self.gpu_count / 3600.0


def is_real_gpu_run(run: RunRecord) -> bool:
    return bool(
        run.gpu_count > 0
        and run.gpu_type
        and run.gpu_type != "MOCK-GPU"
        and run.gpu_uuids
    )


class CandidateRecord(FrozenModel):
    candidate_id: str | None = None
    run_id: str
    condition_id: str
    sequence: str | None = None
    structure_artifact_id: str | None = None
    score_vector: dict[str, float] = Field(default_factory=dict)
    failure_tags: tuple[str, ...] = ()
    cluster_id: str | None = None
    is_unique_success: bool = False

    @model_validator(mode="after")
    def assign_id(self) -> CandidateRecord:
        expected = content_id(
            "candidate",
            self.model_dump(
                exclude={"candidate_id"}, mode="json", exclude_computed_fields=True
            ),
        )
        if self.candidate_id is not None and self.candidate_id != expected:
            raise ValueError(f"candidate_id mismatch; expected {expected}")
        object.__setattr__(self, "candidate_id", expected)
        return self


class TrajectoryRecord(FrozenModel):
    trajectory_id: str | None = None
    run_id: str
    candidate_id: str | None = None
    condition_id: str
    state_count: int = Field(ge=1)
    artifact: ArtifactRef
    terminal_success: bool | None = None

    @model_validator(mode="after")
    def assign_id(self) -> TrajectoryRecord:
        expected = content_id(
            "trajectory",
            self.model_dump(
                exclude={"trajectory_id"}, mode="json", exclude_computed_fields=True
            ),
        )
        if self.trajectory_id is not None and self.trajectory_id != expected:
            raise ValueError(f"trajectory_id mismatch; expected {expected}")
        object.__setattr__(self, "trajectory_id", expected)
        return self


class CostEvent(FrozenModel):
    event_id: str | None = None
    run_id: str
    category: Literal["compute", "storage", "network", "license", "human", "wet_lab"]
    quantity: float = Field(ge=0)
    unit: str
    currency: str | None = None
    unit_price: float | None = Field(default=None, ge=0)
    quote_snapshot_uri: str | None = None
    recorded_at: datetime = Field(default_factory=utc_now)

    @model_validator(mode="after")
    def assign_id(self) -> CostEvent:
        expected = content_id(
            "cost",
            self.model_dump(exclude={"event_id"}, mode="json", exclude_computed_fields=True),
        )
        if self.event_id is not None and self.event_id != expected:
            raise ValueError(f"event_id mismatch; expected {expected}")
        object.__setattr__(self, "event_id", expected)
        return self

    @computed_field
    @property
    def amount(self) -> float | None:
        return None if self.unit_price is None else self.quantity * self.unit_price


class GateCheck(FrozenModel):
    name: str
    status: CheckStatus
    observed: Any = None
    expected: str
    evidence: tuple[str, ...] = ()
    message: str


class GateDecision(FrozenModel):
    schema_version: Literal["1.0"] = "1.0"
    gate: Literal["T"] = "T"
    status: GateStatus
    evaluated_at: datetime = Field(default_factory=utc_now)
    benchmark_snapshot_hash: str | None = None
    checks: tuple[GateCheck, ...]
    blockers: tuple[str, ...] = ()
    next_actions: tuple[str, ...] = ()
