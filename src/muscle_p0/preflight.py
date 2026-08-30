from __future__ import annotations

import json
import os
import platform
import re
import shutil
import subprocess
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from .adapters import load_adapter_spec
from .io import load_yaml
from .materials import validate_material_catalog
from .registry import load_cards, validate_registry


class RuntimeProfile(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    schema_version: Literal["1.0"] = "1.0"
    profile_name: str
    provider: Literal["tencent", "aliyun", "other"]
    region: str
    instance_type: str
    billing_mode: Literal["on_demand", "monthly", "spot", "unknown"]
    hourly_instance_price_rmb: float | None = Field(default=None, ge=0)
    expected_gpu_count: int = Field(ge=1)
    allowed_gpu_name_patterns: tuple[str, ...]
    minimum_gpu_memory_mib: int = Field(ge=1)
    minimum_driver_major: int = Field(default=525, ge=1)
    minimum_host_memory_gib: int = Field(default=64, ge=1)
    minimum_work_disk_free_gib: int = Field(default=500, ge=1)
    work_dir: Path = Path("/mnt/muscle")
    checkpoint_dir: Path = Path("/mnt/muscle/checkpoints")
    cache_dir: Path = Path("/mnt/muscle/cache")
    required_models: tuple[str, ...]
    require_docker: bool = True
    require_nvidia_container_runtime: bool = True


class ReadinessCheck(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    name: str
    status: Literal["pass", "fail", "needs_review"]
    expected: str
    observed: str
    action: str | None = None


def load_runtime_profile(path: Path) -> RuntimeProfile:
    return RuntimeProfile.model_validate(load_yaml(path))


def _command(args: list[str], timeout: int = 20) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        args,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def _memory_gib() -> float:
    pages = os.sysconf("SC_PHYS_PAGES")
    page_size = os.sysconf("SC_PAGE_SIZE")
    return pages * page_size / (1024**3)


def _gpu_inventory() -> tuple[list[dict[str, object]], str | None]:
    if not shutil.which("nvidia-smi"):
        return [], "nvidia-smi is not installed or not on PATH"
    result = _command(
        [
            "nvidia-smi",
            "--query-gpu=index,uuid,name,memory.total,driver_version",
            "--format=csv,noheader,nounits",
        ]
    )
    if result.returncode != 0:
        return [], result.stderr.strip() or "nvidia-smi returned non-zero"
    inventory: list[dict[str, object]] = []
    for line in result.stdout.splitlines():
        parts = [part.strip() for part in line.split(",", maxsplit=4)]
        if len(parts) != 5:
            return [], f"unexpected nvidia-smi row: {line}"
        inventory.append(
            {
                "index": int(parts[0]),
                "uuid": parts[1],
                "name": parts[2],
                "memory_mib": int(float(parts[3])),
                "driver_version": parts[4],
            }
        )
    return inventory, None


def _add(
    checks: list[ReadinessCheck],
    name: str,
    condition: bool,
    expected: str,
    observed: str,
    action: str | None = None,
) -> None:
    checks.append(
        ReadinessCheck(
            name=name,
            status="pass" if condition else "fail",
            expected=expected,
            observed=observed,
            action=None if condition else action,
        )
    )


def _repo_checks(root: Path, profile: RuntimeProfile, checks: list[ReadinessCheck]) -> None:
    registry = validate_registry(root / "p0/model_cards")
    _add(
        checks,
        "model_registry_schema",
        bool(registry["valid"]),
        "all model cards validate",
        json.dumps(registry, ensure_ascii=False, sort_keys=True),
        "Fix model-card schema errors before provisioning a GPU host.",
    )
    material_report = validate_material_catalog(
        root / "p0/materials/models.yaml", root / "p0/model_cards"
    )
    _add(
        checks,
        "material_catalog",
        bool(material_report["valid"]),
        "seven pinned repositories match model cards",
        json.dumps(material_report, ensure_ascii=False, sort_keys=True),
        "Run `muscle-p0 materials validate` and resolve every mismatch.",
    )
    cards = {card.model_name: card for card in load_cards(root / "p0/model_cards")}
    unknown = sorted(set(profile.required_models) - set(cards))
    _add(
        checks,
        "required_model_set",
        not unknown,
        "every required model exists in the registry",
        f"unknown={unknown}",
        "Use only names from p0/model_cards or add a reviewed model card.",
    )
    missing_specs = [
        name
        for name in profile.required_models
        if not (root / "p0/adapters" / f"{name}.yaml").exists()
    ]
    _add(
        checks,
        "adapter_specs",
        not missing_specs,
        "every required model has an adapter spec",
        f"missing={missing_specs}",
        "Add the missing adapter specification.",
    )
    waves = tuple(sorted((root / "p0/pilot").glob("wave*.yaml")))
    _add(
        checks,
        "first_wave_manifests",
        len(waves) >= 3,
        "at least three staged pilot wave manifests",
        f"found={[path.name for path in waves]}",
        "Restore the versioned wave manifests under p0/pilot.",
    )


def _host_checks(profile: RuntimeProfile, checks: list[ReadinessCheck]) -> list[dict[str, object]]:
    system = platform.system()
    machine = platform.machine()
    _add(
        checks,
        "operating_system",
        system == "Linux",
        "Linux GPU host",
        f"{system} {platform.release()}",
        "Use an x86_64 Linux GPU image; Ubuntu 22.04 is the tested target.",
    )
    _add(
        checks,
        "architecture",
        machine == "x86_64",
        "x86_64",
        machine,
        "Select an x86_64 cloud image.",
    )
    memory = _memory_gib()
    _add(
        checks,
        "host_memory",
        memory >= profile.minimum_host_memory_gib,
        f">={profile.minimum_host_memory_gib} GiB",
        f"{memory:.1f} GiB",
        "Resize the instance or reduce the approved workload tier.",
    )
    for tool in ("git", "python3", "age", "nvidia-smi"):
        found = shutil.which(tool)
        _add(
            checks,
            f"tool_{tool}",
            found is not None,
            f"{tool} available",
            found or "missing",
            f"Install {tool} using the reviewed Ansible playbook.",
        )
    if profile.require_docker:
        docker = shutil.which("docker")
        _add(
            checks,
            "docker_cli",
            docker is not None,
            "Docker CLI available",
            docker or "missing",
            "Install Docker using the reviewed Ansible playbook.",
        )
        if docker:
            info = _command([docker, "info", "--format", "{{json .Runtimes}}"])
            _add(
                checks,
                "docker_daemon",
                info.returncode == 0,
                "Docker daemon reachable by current user",
                info.stdout.strip() or info.stderr.strip(),
                "Start Docker and grant the launch user access without exposing its socket.",
            )
            if info.returncode == 0 and profile.require_nvidia_container_runtime:
                _add(
                    checks,
                    "nvidia_container_runtime",
                    "nvidia" in info.stdout.lower(),
                    "NVIDIA runtime registered with Docker",
                    info.stdout.strip(),
                    "Install nvidia-container-toolkit and run nvidia-ctk runtime configure.",
                )
    inventory, gpu_error = _gpu_inventory()
    _add(
        checks,
        "gpu_inventory",
        gpu_error is None,
        "nvidia-smi returns a parseable inventory",
        gpu_error or json.dumps(inventory, ensure_ascii=False),
        "Repair the cloud image/driver before installing model environments.",
    )
    if inventory:
        _add(
            checks,
            "gpu_count",
            len(inventory) >= profile.expected_gpu_count,
            f">={profile.expected_gpu_count} GPUs",
            str(len(inventory)),
            "Confirm the rented instance type and GPU passthrough.",
        )
        minimum_memory = min(int(str(gpu["memory_mib"])) for gpu in inventory)
        _add(
            checks,
            "gpu_memory",
            minimum_memory >= profile.minimum_gpu_memory_mib,
            f"every GPU >= {profile.minimum_gpu_memory_mib} MiB",
            f"minimum={minimum_memory} MiB",
            "Select a larger-memory profile or use only the V100-compatible wave.",
        )
        names = [str(gpu["name"]) for gpu in inventory]
        names_allowed = all(
            any(
                re.search(pattern, name, re.IGNORECASE)
                for pattern in profile.allowed_gpu_name_patterns
            )
            for name in names
        )
        _add(
            checks,
            "gpu_model",
            names_allowed,
            f"matches one of {profile.allowed_gpu_name_patterns}",
            str(names),
            "Use a profile that explicitly permits the observed GPU model.",
        )
        driver_majors = [
            int(str(gpu["driver_version"]).split(".", maxsplit=1)[0])
            for gpu in inventory
        ]
        _add(
            checks,
            "driver_version",
            min(driver_majors) >= profile.minimum_driver_major,
            f"driver major >= {profile.minimum_driver_major}",
            str([gpu["driver_version"] for gpu in inventory]),
            "Use the provider GPU image or upgrade through the provider-supported path.",
        )
    for name, path in (
        ("work_dir", profile.work_dir),
        ("checkpoint_dir", profile.checkpoint_dir),
        ("cache_dir", profile.cache_dir),
    ):
        _add(
            checks,
            name,
            path.exists() and path.is_dir(),
            f"existing directory {path}",
            "present" if path.exists() else "missing",
            "Run the reviewed host bootstrap/Ansible playbook.",
        )
    if profile.work_dir.exists():
        free_gib = shutil.disk_usage(profile.work_dir).free / (1024**3)
        _add(
            checks,
            "work_disk_free",
            free_gib >= profile.minimum_work_disk_free_gib,
            f">={profile.minimum_work_disk_free_gib} GiB free",
            f"{free_gib:.1f} GiB free",
            "Attach/resize the data disk or clear only explicitly disposable cache data.",
        )
    return inventory


def _launch_checks(root: Path, profile: RuntimeProfile, checks: list[ReadinessCheck]) -> None:
    cards = {card.model_name: card for card in load_cards(root / "p0/model_cards")}
    for name in profile.required_models:
        card = cards.get(name)
        if card is None:
            continue
        _add(
            checks,
            f"frozen_card_{name}",
            bool(card.complete_for_gate),
            "commit/checkpoint/container/cutoff/license snapshot are frozen",
            f"complete_for_gate={card.complete_for_gate}",
            "Finish checkpoint download, hashing, image build, cutoff review and license review.",
        )
        spec_path = root / "p0/adapters" / f"{name}.yaml"
        if not spec_path.exists():
            continue
        spec = load_adapter_spec(spec_path)
        _add(
            checks,
            f"immutable_image_{name}",
            spec.immutable_image is not None and spec.resolved_digest == card.container_digest,
            "adapter image is digest-pinned and matches the model card",
            f"adapter={spec.resolved_digest}, card={card.container_digest}",
            "Build the model-specific image, record RepoDigest, and update both files.",
        )
        checkpoint_path = profile.checkpoint_dir / name
        checkpoint_ready = checkpoint_path.is_dir() and any(checkpoint_path.iterdir())
        _add(
            checks,
            f"checkpoint_{name}",
            checkpoint_ready,
            f"non-empty checkpoint directory {checkpoint_path}",
            "ready" if checkpoint_ready else "missing/empty",
            "Follow `muscle-p0 materials plan`, then compute and record SHA256.",
        )
        if spec.immutable_image and shutil.which("docker"):
            inspected = _command(["docker", "image", "inspect", spec.immutable_image])
            _add(
                checks,
                f"local_image_{name}",
                inspected.returncode == 0,
                f"local image {spec.immutable_image}",
                "present" if inspected.returncode == 0 else inspected.stderr.strip(),
                "Build or pull the exact digest-pinned adapter image.",
            )
    public = root / "p0/benchmarks/v1/public.jsonl"
    manifest = root / "p0/benchmarks/v1/split-manifest.json"
    _add(
        checks,
        "frozen_benchmark",
        public.is_file() and manifest.is_file(),
        "frozen public benchmark and split manifest",
        f"public={public.is_file()}, manifest={manifest.is_file()}",
        "Curate 500+ conditions, appoint the holdout owner, and run benchmark freeze.",
    )


def run_preflight(
    root: Path,
    profile: RuntimeProfile,
    level: Literal["repo", "host", "launch"],
) -> dict[str, object]:
    root = root.resolve()
    checks: list[ReadinessCheck] = []
    _repo_checks(root, profile, checks)
    inventory: list[dict[str, object]] = []
    if level in {"host", "launch"}:
        inventory = _host_checks(profile, checks)
    if level == "launch":
        _launch_checks(root, profile, checks)
    failures = [check for check in checks if check.status == "fail"]
    return {
        "profile": profile.model_dump(mode="json"),
        "level": level,
        "status": "pass" if not failures else "fail",
        "checks": [check.model_dump(mode="json") for check in checks],
        "blockers": [check.name for check in failures],
        "next_actions": [check.action for check in failures if check.action],
        "gpu_inventory": inventory,
    }
