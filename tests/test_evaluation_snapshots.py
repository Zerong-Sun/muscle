"""Run the archived evaluation suites in isolation under the repository's default pytest."""

import hashlib
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import pytest

BASE = Path(__file__).resolve().parents[1] / "evaluations/2026-12-26"


def run(directory: str, *args: str) -> None:
    # Several archives use the same module name (audit.py) for different evidence sets.
    result = subprocess.run(
        [sys.executable, "-B", *args],
        cwd=BASE / directory,
        env={**os.environ, "OPENBLAS_NUM_THREADS": "1"},
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=90,
    )
    assert result.returncode == 0, result.stdout


@pytest.mark.parametrize(
    ("directory", "suite"),
    [
        ("paired_evidence", "test_evidence"),
        ("phase1", "test_phase1"),
        ("phase2", "test_phase2"),
        ("phase3", "test_phase3"),
        ("phase3_execution", "test_execution"),
    ],
)
def test_archive(directory: str, suite: str) -> None:
    if directory == "phase2" and importlib.util.find_spec("scipy") is None:
        pytest.skip("phase2 uses the alkali optional dependencies")
    run(directory, "-m", "unittest", suite)


def test_manifests() -> None:
    execution = BASE / "phase3_execution"
    legacy = execution / "history/v3.1"
    for folder in (BASE / "phase3", execution, legacy):
        manifest = (folder / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        assert manifest
        for line in manifest:
            expected, name = line.split("  ", 1)
            path = folder / name
            if folder == legacy:
                # Only files that changed have separate historical copies.
                if name == "test_execution.py":
                    path = legacy / "test_execution.py.txt"
                elif not path.exists():
                    path = execution / name
            assert hashlib.sha256(path.read_bytes()).hexdigest() == expected, path


def test_receipts(tmp_path: Path) -> None:
    run("phase3_execution", "audit_run.py", "--repeat", "verification")
    destination = str(tmp_path / "regression")
    run("phase3_execution", "execute.py", "--output", destination)
    run("phase3_execution", "audit_run.py", "--repeat", destination)
