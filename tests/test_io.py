from __future__ import annotations

import os
from pathlib import Path

import pytest

from muscle_p0.io import load_jsonl, write_json, write_jsonl
from muscle_p0.models import BenchmarkCondition, TaskType


def test_atomic_writer_refuses_to_overwrite_immutable_artifact(tmp_path: Path) -> None:
    path = tmp_path / "artifact.json"
    write_json(path, {"version": 1})
    with pytest.raises(FileExistsError, match="refusing to overwrite"):
        write_json(path, {"version": 2})
    assert path.read_text() == '{\n  "version": 1\n}\n'


def test_atomic_writer_preserves_artifact_created_while_flushing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path = tmp_path / "artifact.json"
    real_fsync = os.fsync

    def finish_other_writer(fd: int) -> None:
        real_fsync(fd)
        path.write_text("existing artifact\n")

    monkeypatch.setattr(os, "fsync", finish_other_writer)
    with pytest.raises(FileExistsError, match="refusing to overwrite"):
        write_json(path, {"version": 2})
    assert path.read_text() == "existing artifact\n"
    assert list(tmp_path.iterdir()) == [path]


def test_jsonl_round_trip_excludes_computed_fields(tmp_path: Path) -> None:
    condition = BenchmarkCondition(
        task_type=TaskType.PROTEIN_BINDER,
        source_name="fixture",
        source_version="v1",
        source_uri="local://fixture",
        target_id="target",
        target_family="family",
        length=100,
        primary_metric="unique_success",
    )
    path = tmp_path / "conditions.jsonl"
    write_jsonl(path, [condition])
    assert "dedup_key" not in path.read_text()
    loaded = load_jsonl(path, BenchmarkCondition)
    assert loaded == [condition]


def test_jsonl_reports_the_corrupt_line_number(tmp_path: Path) -> None:
    path = tmp_path / "corrupt.jsonl"
    path.write_text('{"ok": true}\nnot-json\n')
    with pytest.raises(ValueError, match=r"corrupt\.jsonl:2"):
        load_jsonl(path)
