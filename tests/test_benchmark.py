from __future__ import annotations

from pathlib import Path

import pytest

from muscle_p0 import benchmark
from muscle_p0.benchmark import (
    audit_benchmark,
    build_conditions,
    freeze_benchmark,
    split_conditions,
)
from muscle_p0.io import sha256_file, write_jsonl
from muscle_p0.models import BenchmarkCondition, TaskType


def condition(
    index: int, group: int | None = None, release_date: str | None = None
) -> BenchmarkCondition:
    cluster = group if group is not None else index
    return BenchmarkCondition(
        task_type=TaskType.PROTEIN_BINDER if index % 2 else TaskType.MOTIF_SCAFFOLDING,
        source_name="fixture",
        source_version="v1",
        source_uri="local://fixture",
        release_date=release_date,
        target_id=f"target-{index}",
        target_family=f"family-{cluster}",
        sequence_identity_cluster=f"cluster-{cluster}",
        length=80 + index,
        constraints={"index": index},
        primary_metric="metric",
    )


def test_build_deduplicates_semantically(tmp_path: Path) -> None:
    path = tmp_path / "conditions.jsonl"
    records = [condition(1), condition(1), condition(2)]
    write_jsonl(path, records)
    built = build_conditions([path])
    assert len(built) == 2


def test_split_is_group_preserving_and_has_minimum_holdout() -> None:
    records = [condition(index, group=index // 4) for index in range(600)]
    public, holdout = split_conditions(records, holdout_minimum=100)
    public_groups = {record.sequence_identity_cluster for record in public}
    holdout_groups = {record.sequence_identity_cluster for record in holdout}
    assert len(holdout) >= 100
    assert public_groups.isdisjoint(holdout_groups)
    assert len(public) + len(holdout) == 600


def test_split_refuses_too_small_benchmark() -> None:
    records = [condition(index) for index in range(100)]
    try:
        split_conditions(records, holdout_minimum=100)
    except ValueError as exc:
        assert "not enough conditions" in str(exc)
    else:
        raise AssertionError("small benchmark should not be split")


def test_temporal_holdout_uses_latest_model_cutoff_and_preserves_groups() -> None:
    records = [
        condition(
            index,
            group=index // 2,
            release_date="2025-01-01" if index < 120 else "2023-01-01",
        )
        for index in range(600)
    ]
    public, holdout = split_conditions(
        records,
        holdout_minimum=100,
        latest_training_cutoff="2024-01-01",
    )
    assert all(record in holdout for record in records[:120])
    public_groups = {record.sequence_identity_cluster for record in public}
    holdout_groups = {record.sequence_identity_cluster for record in holdout}
    assert public_groups.isdisjoint(holdout_groups)


def test_split_preserves_connected_target_and_family_components() -> None:
    records = [condition(index) for index in range(600)]

    def replace(index: int, *, target: str, family: str) -> BenchmarkCondition:
        payload = records[index].model_dump(
            mode="json",
            exclude={"condition_id"},
            exclude_computed_fields=True,
        )
        payload.update(
            {
                "target_id": target,
                "target_family": family,
                "sequence_identity_cluster": None,
            }
        )
        return BenchmarkCondition.model_validate(payload)

    records[:3] = [
        replace(0, target="shared-target", family="family-a"),
        replace(1, target="shared-target", family="family-b"),
        replace(2, target="other-target", family="family-b"),
    ]
    public, holdout = split_conditions(records)
    public_ids = {record.condition_id for record in public}
    bridged_ids = {record.condition_id for record in records[:3]}
    assert bridged_ids.issubset(public_ids) or bridged_ids.isdisjoint(public_ids)
    assert len(public) + len(holdout) == 600


def test_freeze_and_audit_hash_the_exact_persisted_json(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def fake_seal(
        holdout: list[BenchmarkCondition], output_path: Path, recipient: str
    ) -> str:
        assert holdout
        assert recipient == "age1fixture"
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_bytes(b"encrypted-fixture")
        return sha256_file(output_path)

    monkeypatch.setattr(benchmark, "seal_holdout", fake_seal)
    public = tmp_path / "public.jsonl"
    manifest = tmp_path / "split-manifest.json"
    sealed = tmp_path / "holdout.age"
    frozen = freeze_benchmark(
        [condition(index) for index in range(500)],
        public_output=public,
        manifest_output=manifest,
        sealed_holdout_output=sealed,
        holdout_ciphertext_uri="cos://private/holdout.age",
        age_recipient="age1fixture",
        source_snapshots={"fixture": "a" * 40},
    )
    assert frozen.public_sha256 == sha256_file(public)
    assert frozen.holdout_ciphertext_sha256 == sha256_file(sealed)
    assert audit_benchmark(public, manifest)["valid"] is True


def test_freeze_preflights_all_outputs_before_encryption(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    public = tmp_path / "public.jsonl"
    public.write_text("existing\n")
    called = False

    def fake_seal(*args: object, **kwargs: object) -> str:
        nonlocal called
        called = True
        return "a" * 64

    monkeypatch.setattr(benchmark, "seal_holdout", fake_seal)
    with pytest.raises(FileExistsError, match="refusing to overwrite"):
        freeze_benchmark(
            [condition(index) for index in range(500)],
            public_output=public,
            manifest_output=tmp_path / "manifest.json",
            sealed_holdout_output=tmp_path / "holdout.age",
            holdout_ciphertext_uri="cos://private/holdout.age",
            age_recipient="age1fixture",
            source_snapshots={"fixture": "a" * 40},
        )
    assert not called


def test_freeze_enforces_preregistered_task_minimums(tmp_path: Path) -> None:
    records = [condition(index) for index in range(500)]
    with pytest.raises(ValueError, match="task minimums"):
        freeze_benchmark(
            records,
            public_output=tmp_path / "public.jsonl",
            manifest_output=tmp_path / "manifest.json",
            sealed_holdout_output=tmp_path / "holdout.age",
            holdout_ciphertext_uri="cos://private/holdout.age",
            age_recipient="age1fixture",
            source_snapshots={"fixture": "a" * 40},
            minimum_by_task={"protein_binder": 300, "motif_scaffolding": 300},
        )
