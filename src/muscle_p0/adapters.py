from __future__ import annotations

import json
import os
import re
import subprocess
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any, Literal, cast

from pydantic import BaseModel, ConfigDict, Field

from .io import load_yaml
from .models import BenchmarkCondition, Capability, ModelCard, RunStatus


def query_gpu_metadata(gpu_index: int) -> tuple[str | None, tuple[str, ...]]:
    try:
        result = subprocess.run(
            [
                "nvidia-smi",
                "--query-gpu=index,uuid,name",
                "--format=csv,noheader,nounits",
            ],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return None, ()
    if result.returncode != 0:
        return None, ()
    for line in result.stdout.splitlines():
        parts = [part.strip() for part in line.split(",", maxsplit=2)]
        if len(parts) == 3 and parts[0] == str(gpu_index):
            return parts[2], (parts[1],)
    return None, ()


class AdapterSpec(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    model_name: str
    image: str
    image_digest: str | None = Field(default=None, pattern=r"^sha256:[0-9a-f]{64}$")
    executable: tuple[str, ...] = ("/opt/muscle-adapter",)
    environment: dict[str, str] = Field(default_factory=dict)
    environment_from_host: tuple[str, ...] = ()
    mounts: tuple[str, ...] = ()
    timeout_seconds: int = Field(default=43200, ge=1)

    @property
    def immutable_image(self) -> str | None:
        if self.image_digest:
            return f"{self.image}@{self.image_digest}"
        if re.fullmatch(r".+@sha256:[0-9a-f]{64}", self.image):
            return self.image
        return None

    @property
    def resolved_digest(self) -> str | None:
        if self.image_digest:
            return self.image_digest
        if re.fullmatch(r".+@sha256:[0-9a-f]{64}", self.image):
            return f"sha256:{self.image.rsplit('@sha256:', 1)[1]}"
        return None


class AdapterCandidate(BaseModel):
    model_config = ConfigDict(extra="forbid")

    sequence: str | None = None
    structure_file: str | None = None
    score_vector: dict[str, float] = Field(default_factory=dict)
    failure_tags: tuple[str, ...] = ()
    cluster_id: str | None = None
    is_unique_success: bool = False


class AdapterInput(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    condition: BenchmarkCondition
    batch_size: int = Field(ge=1)
    seed: int
    cache_mode: Literal["cold", "warm"]


class AdapterResult(BaseModel):
    model_config = ConfigDict(extra="forbid")

    status: RunStatus
    samples_attempted: int = 0
    samples_succeeded: int = 0
    usable_labels: int = 0
    unique_successes: int = 0
    peak_vram_mb: float | None = None
    energy_wh: float | None = None
    gpu_type: str | None = None
    gpu_uuids: tuple[str, ...] = ()
    failure_class: str | None = None
    stderr_tail: str | None = None
    output_manifest: Path | None = None
    trajectory_files: tuple[str, ...] = ()
    trajectory_state_counts: dict[str, int] = Field(default_factory=dict)
    candidates: tuple[AdapterCandidate, ...] = ()


class ModelAdapter(ABC):
    def __init__(self, card: ModelCard, spec: AdapterSpec) -> None:
        if card.model_name != spec.model_name:
            raise ValueError("model card and adapter spec names differ")
        self.card = card
        self.spec = spec

    def capabilities(self) -> Capability:
        return self.card.capability

    def authorize(self, purpose: str) -> None:
        if self.card.role.value == "judge" and purpose not in {
            "frozen_evaluation",
            "benchmark_audit",
        }:
            raise PermissionError(f"judge {self.card.model_name} cannot be used for {purpose}")

    def supports(self, condition: BenchmarkCondition, batch_size: int) -> bool:
        capability = self.capabilities()
        if (
            condition.task_type not in capability.task_types
            or batch_size not in capability.batch_sizes
        ):
            return False
        total_length = (condition.length or 0) + (condition.partner_length or 0)
        if (
            capability.supported_length_max is not None
            and total_length > capability.supported_length_max
        ):
            return False
        if (
            capability.supported_length_min is not None
            and total_length < capability.supported_length_min
        ):
            return False
        return True

    def prepare(self, work_dir: Path) -> None:
        work_dir.mkdir(parents=True, exist_ok=False)

    @abstractmethod
    def infer(
        self,
        condition: BenchmarkCondition,
        *,
        batch_size: int,
        seed: int,
        cache_mode: str,
        gpu_index: int,
        work_dir: Path,
    ) -> AdapterResult: ...

    def normalize(self, result: AdapterResult, work_dir: Path) -> AdapterResult:
        manifest = work_dir / "result.json"
        if manifest.exists():
            payload = json.loads(manifest.read_text())
            payload["output_manifest"] = manifest
            return AdapterResult.model_validate(payload)
        return result

    def collect_artifacts(self, work_dir: Path) -> tuple[Path, ...]:
        return tuple(
            path
            for path in sorted(work_dir.rglob("*"))
            if path.is_file() and path.name not in {"input.json", "stdout.log", "stderr.log"}
        )


class CommandAdapter(ModelAdapter):
    def infer(
        self,
        condition: BenchmarkCondition,
        *,
        batch_size: int,
        seed: int,
        cache_mode: str,
        gpu_index: int,
        work_dir: Path,
    ) -> AdapterResult:
        if not self.supports(condition, batch_size):
            return AdapterResult(status=RunStatus.NOT_APPLICABLE)
        self.authorize("frozen_evaluation" if self.card.role.value == "judge" else "teacher_smoke")
        gpu_type, gpu_uuids = query_gpu_metadata(gpu_index)
        immutable_image = self.spec.immutable_image
        if not immutable_image:
            return AdapterResult(
                status=RunStatus.FAILED,
                failure_class="unfrozen_container",
                stderr_tail="adapter image is not pinned by sha256 digest",
                gpu_type=gpu_type,
                gpu_uuids=gpu_uuids,
            )
        input_path = work_dir / "input.json"
        adapter_input = AdapterInput(
            condition=condition,
            batch_size=batch_size,
            seed=seed,
            cache_mode=cast(Literal["cold", "warm"], cache_mode),
        )
        input_path.write_text(
            json.dumps(
                adapter_input.model_dump(
                    mode="json", exclude_none=True, exclude_computed_fields=True
                ),
                indent=2,
                ensure_ascii=False,
            )
            + "\n"
        )
        command = [
            "docker",
            "run",
            "--rm",
            "--gpus",
            f"device={gpu_index}",
            "--network",
            "none",
            "--mount",
            f"type=bind,src={work_dir.resolve()},dst=/work",
        ]
        for mount in self.spec.mounts:
            command.extend(("--mount", mount))
        for key, value in sorted(self.spec.environment.items()):
            command.extend(("--env", f"{key}={value}"))
        environment = os.environ.copy()
        missing_environment = sorted(
            key for key in self.spec.environment_from_host if key not in environment
        )
        if missing_environment:
            return AdapterResult(
                status=RunStatus.FAILED,
                failure_class="missing_secret_environment",
                stderr_tail=f"missing required host environment: {missing_environment}",
                gpu_type=gpu_type,
                gpu_uuids=gpu_uuids,
            )
        for key in sorted(self.spec.environment_from_host):
            command.extend(("--env", key))
        command.extend(
            (immutable_image, *self.spec.executable, "infer", "/work/input.json", "/work")
        )
        stdout_path = work_dir / "stdout.log"
        stderr_path = work_dir / "stderr.log"
        try:
            with stdout_path.open("wb") as stdout, stderr_path.open("wb") as stderr:
                process = subprocess.run(
                    command,
                    stdout=stdout,
                    stderr=stderr,
                    env=environment,
                    timeout=self.spec.timeout_seconds,
                    check=False,
                )
        except subprocess.TimeoutExpired:
            return AdapterResult(
                status=RunStatus.FAILED,
                failure_class="timeout",
                stderr_tail=f"exceeded {self.spec.timeout_seconds}s timeout",
                gpu_type=gpu_type,
                gpu_uuids=gpu_uuids,
            )
        stderr_tail = stderr_path.read_text(errors="replace")[-4000:]
        if process.returncode != 0:
            return AdapterResult(
                status=RunStatus.FAILED,
                failure_class=(
                    "interrupted"
                    if process.returncode in {-9, 137, 143}
                    else classify_failure(stderr_tail)
                ),
                stderr_tail=stderr_tail,
                gpu_type=gpu_type,
                gpu_uuids=gpu_uuids,
            )
        adapter_result = AdapterResult(
            status=RunStatus.SUCCESS,
            samples_attempted=batch_size,
            gpu_type=gpu_type,
            gpu_uuids=gpu_uuids,
        )
        try:
            normalized = self.normalize(adapter_result, work_dir)
        except Exception as exc:
            return AdapterResult(
                status=RunStatus.FAILED,
                failure_class="corrupt_output",
                stderr_tail=repr(exc)[-4000:],
                gpu_type=gpu_type,
                gpu_uuids=gpu_uuids,
            )
        return normalized.model_copy(
            update={
                "gpu_type": normalized.gpu_type or gpu_type,
                "gpu_uuids": normalized.gpu_uuids or gpu_uuids,
            }
        )


class MockAdapter(ModelAdapter):
    def infer(
        self,
        condition: BenchmarkCondition,
        *,
        batch_size: int,
        seed: int,
        cache_mode: str,
        gpu_index: int,
        work_dir: Path,
    ) -> AdapterResult:
        del seed, cache_mode, gpu_index
        if not self.supports(condition, batch_size):
            return AdapterResult(status=RunStatus.NOT_APPLICABLE)
        self.authorize("frozen_evaluation" if self.card.role.value == "judge" else "teacher_smoke")
        payload = {
            "status": "success",
            "samples_attempted": batch_size,
            "samples_succeeded": batch_size,
            "usable_labels": batch_size,
            "unique_successes": max(1, batch_size // 2),
            "peak_vram_mb": 1024.0,
            "energy_wh": 1.0,
            "gpu_type": "MOCK-GPU",
            "gpu_uuids": ["GPU-MOCK-0"],
            "candidates": [
                {
                    "sequence": "A" * max(1, condition.length or 1),
                    "score_vector": {"mock_score": 1.0},
                    "cluster_id": f"mock-cluster-{index}",
                    "is_unique_success": index < max(1, batch_size // 2),
                }
                for index in range(batch_size)
            ],
        }
        if self.card.capability.supports_trajectory:
            trajectory_path = work_dir / "trajectory.json"
            trajectory_path.write_text('{"states":[{"step":0},{"step":1}]}\n')
            payload["trajectory_files"] = [trajectory_path.name]
            payload["trajectory_state_counts"] = {trajectory_path.name: 2}
        (work_dir / "result.json").write_text(json.dumps(payload) + "\n")
        (work_dir / "sample.cif").write_text("data_mock\n#\n")
        return self.normalize(AdapterResult(status=RunStatus.SUCCESS), work_dir)


def classify_failure(stderr: str) -> str:
    lowered = stderr.lower()
    patterns = (
        (r"out of memory|cuda.*oom|cublas.*alloc", "oom"),
        (r"no space left|disk quota", "storage_exhausted"),
        (r"license|permission denied|forbidden|unauthorized", "license_or_access"),
        (r"checksum|sha256|corrupt", "artifact_corrupt"),
    )
    for pattern, name in patterns:
        if re.search(pattern, lowered):
            return name
    return "process_error"


def load_adapter_spec(path: Path) -> AdapterSpec:
    return AdapterSpec.model_validate(load_yaml(path))


def make_adapter(card: ModelCard, spec: AdapterSpec, *, mock: bool = False) -> ModelAdapter:
    return MockAdapter(card, spec) if mock else CommandAdapter(card, spec)


def adapter_doctor(card: ModelCard, spec: AdapterSpec) -> dict[str, Any]:
    issues: list[str] = []
    if card.model_name != spec.model_name:
        issues.append("model card name does not match adapter spec")
    if not spec.immutable_image:
        issues.append("container image digest is not frozen")
    if card.container_digest and spec.resolved_digest != card.container_digest:
        issues.append("adapter image digest does not match model card")
    if not card.commit:
        issues.append("repository commit is not frozen")
    if not card.checkpoint_sha256:
        issues.append("checkpoint SHA256 is missing")
    return {
        "model_name": card.model_name,
        "ready": not issues,
        "image": spec.immutable_image or spec.image,
        "issues": issues,
    }
