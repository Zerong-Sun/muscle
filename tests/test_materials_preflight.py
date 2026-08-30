from __future__ import annotations

import subprocess
from pathlib import Path

from muscle_p0 import preflight
from muscle_p0.materials import checkpoint_inventory, validate_material_catalog
from muscle_p0.preflight import load_runtime_profile, run_preflight


def test_material_catalog_matches_model_cards() -> None:
    report = validate_material_catalog(
        Path("p0/materials/models.yaml"), Path("p0/model_cards")
    )
    assert report["valid"] is True
    assert report["models"] == 7


def test_checkpoint_inventory_is_deterministic(tmp_path: Path) -> None:
    checkpoint = tmp_path / "checkpoint"
    (checkpoint / "nested").mkdir(parents=True)
    (checkpoint / "weights.bin").write_bytes(b"weights")
    (checkpoint / "nested" / "config.json").write_text("{}\n")
    first = checkpoint_inventory(checkpoint)
    second = checkpoint_inventory(checkpoint)
    assert first["aggregate_sha256"] == second["aggregate_sha256"]
    assert first["file_count"] == 2
    (checkpoint / "weights.bin").write_bytes(b"changed")
    third = checkpoint_inventory(checkpoint)
    assert third["aggregate_sha256"] != first["aggregate_sha256"]


def test_repo_preflight_passes_without_gpu() -> None:
    profile = load_runtime_profile(Path("p0/runtime/gpu-handoff.example.yaml"))
    report = run_preflight(Path("."), profile, "repo")
    assert report["status"] == "pass"
    assert report["blockers"] == []


def test_gpu_inventory_parser(monkeypatch) -> None:  # type: ignore[no-untyped-def]
    monkeypatch.setattr(preflight.shutil, "which", lambda _: "/usr/bin/nvidia-smi")
    completed = subprocess.CompletedProcess(
        args=["nvidia-smi"],
        returncode=0,
        stdout="0, GPU-a, NVIDIA V100-SXM2-32GB, 32768, 535.129.03\n",
        stderr="",
    )
    monkeypatch.setattr(preflight, "_command", lambda *_args, **_kwargs: completed)
    inventory, error = preflight._gpu_inventory()
    assert error is None
    assert inventory[0]["memory_mib"] == 32768
    assert inventory[0]["name"] == "NVIDIA V100-SXM2-32GB"
