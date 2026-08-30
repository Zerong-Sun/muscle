from __future__ import annotations

from datetime import UTC, datetime, timedelta

import pytest
from pydantic import ValidationError

from muscle_p0.models import (
    AccessTier,
    ArtifactRef,
    BenchmarkCondition,
    Capability,
    LicenseGrant,
    ModelCard,
    ModelRole,
    OutputType,
    RunRecord,
    RunStatus,
    TaskType,
)


def test_condition_id_is_stable_and_content_addressed() -> None:
    payload = {
        "task_type": "protein_binder",
        "source_name": "fixture",
        "source_version": "v1",
        "source_uri": "local://fixture",
        "target_id": "target-1",
        "target_family": "family-1",
        "length": 100,
        "constraints": {"x": 1},
        "primary_metric": "unique_success",
    }
    first = BenchmarkCondition.model_validate(payload)
    second = BenchmarkCondition.model_validate(payload)
    assert first.condition_id == second.condition_id
    with pytest.raises(ValidationError, match="content-derived"):
        BenchmarkCondition.model_validate({**payload, "condition_id": "cond_wrong"})


def test_judge_cannot_authorize_training_output() -> None:
    with pytest.raises(ValidationError, match="judge cards"):
        ModelCard(
            model_name="bad-judge",
            role=ModelRole.JUDGE,
            version="v1",
            repository="https://example.test",
            access_tier=AccessTier.RESEARCH_ONLY,
            license=LicenseGrant(
                inference_allowed=True,
                output_training_allowed=True,
            ),
            capability=Capability(
                task_types=(TaskType.MONOMER,),
                outputs=(OutputType.STRUCTURE,),
            ),
            trajectory_or_logits_available=False,
        )


def test_training_view_requires_explicit_grants() -> None:
    card = ModelCard(
        model_name="teacher",
        role=ModelRole.TEACHER,
        version="v1",
        repository="https://example.test",
        access_tier=AccessTier.RESEARCH_ONLY,
        license=LicenseGrant(inference_allowed=True, output_training_allowed=None),
        capability=Capability(
            task_types=(TaskType.MONOMER,),
            outputs=(OutputType.STRUCTURE,),
        ),
        trajectory_or_logits_available=False,
    )
    assert not card.eligible_for_training_view


def test_artifact_id_is_derived_from_hash_and_uri() -> None:
    artifact = ArtifactRef(
        uri="file:///tmp/example.cif",
        sha256="a" * 64,
        media_type="chemical/x-cif",
        size_bytes=10,
        created_at=datetime(2026, 1, 1, tzinfo=UTC),
    )
    assert artifact.artifact_id.startswith("artifact_")


def test_run_rejects_impossible_unique_success_count() -> None:
    started = datetime(2026, 1, 1, tzinfo=UTC)
    with pytest.raises(ValidationError, match="unique_successes exceeds"):
        RunRecord(
            run_id="run-fixture",
            model_name="rfd3",
            model_version="v1",
            condition_id="cond-fixture",
            config_hash="a" * 64,
            seed=11,
            batch_size=1,
            cache_mode="cold",
            status=RunStatus.SUCCESS,
            started_at=started,
            finished_at=started + timedelta(seconds=1),
            wall_seconds=1,
            gpu_count=1,
            samples_attempted=1,
            samples_succeeded=1,
            unique_successes=2,
        )


def test_model_card_requires_immutable_hash_formats() -> None:
    with pytest.raises(ValidationError):
        ModelCard(
            model_name="teacher",
            role=ModelRole.TEACHER,
            version="v1",
            repository="https://example.test",
            commit="main",
            container_digest="latest",
            access_tier=AccessTier.RESEARCH_ONLY,
            license=LicenseGrant(),
            capability=Capability(
                task_types=(TaskType.MONOMER,), outputs=(OutputType.STRUCTURE,)
            ),
            trajectory_or_logits_available=False,
        )
