"""Test explicit endpoint/source approval and preservation of native labels."""

import csv
from importlib import import_module
from pathlib import Path


def registry_module(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"))
    return import_module("endpoint_registry")


def test_new_source_is_reviewed_for_one_native_endpoint(monkeypatch, tmp_path):
    registry = registry_module(monkeypatch)
    observation = {
        "task_id": "far_uv_cd_after_alkali_exposure",
        "domain": "enzyme",
        "unit": "mdeg",
        "denominator": "same_construct_untreated",
        "study_id": "reviewed-study",
        "source_id": "reviewed-paper",
        "duplicate_of": "",
        "evidence_role": "direct",
        "sequence_status": "verified_complete",
        "label_kind": "interval",
        "candidate_status": "direct_full_sequence_candidate",
        "model_eligible": "false",
    }
    assert registry.strict_eligibility_reason(observation)
    path = tmp_path / "review.csv"
    with path.open("w", encoding="utf-8", newline="") as stream:
        fields = (*registry.KEY_FIELDS, "review_status", "source_url", "review_basis")
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        writer.writerow(
            {
                **dict(zip(registry.KEY_FIELDS, registry.review_key(observation), strict=True)),
                "review_status": "strict_reviewed",
                "source_url": "https://example.org/audited-article",
                "review_basis": "Reviewed full sample and same-construct untreated reference.",
            }
        )
    additional = registry.load_additional_reviews(path)
    approved = registry.STRICT_SOURCE_REVIEWS | additional.keys()
    assert registry.strict_eligibility_reason(observation, approved) == ""
    metadata = registry.endpoint_metadata(observation["task_id"])
    assert metadata["subendpoint"] == "P-shape"
    assert registry.evidence_use(observation, {}, metadata, approved) == (
        "A",
        "strict_new_source_reviewed",
        "requires_grouped_split_review",
    )
    for changed in (
        {"unit": "percent"},
        {"denominator": "arbitrary_maximum"},
        {"label_kind": "qualitative"},
        {"evidence_role": "conflict"},
        {"sequence_status": "reference_only"},
        {"duplicate_of": "known-duplicate"},
    ):
        assert registry.strict_eligibility_reason({**observation, **changed}, approved)


def test_measurement_context_preserves_recovery_and_unknown_time(monkeypatch):
    registry = registry_module(monkeypatch)
    import json

    base = {
        "task_id": "insulin_other_related_substances_fraction",
        "readout_protocol_json": "{}",
        "exposure_metadata_json": "{}",
        "protocol_steps_json": '[{"step": "neutralization", "ph": 7.4}]',
    }
    unknown, metadata = registry.measurement_context(base)
    assert unknown == "after_neutralization_time_unspecified"
    assert json.loads(metadata)["recorded_protocol_steps"][0]["ph"] == 7.4
    recovered, metadata = registry.measurement_context(
        {
            **base,
            "readout_protocol_json": '{"storage_after_neutralization_h": 336}',
        }
    )
    assert recovered == "after_post_neutralization_storage"
    assert json.loads(metadata)["recorded_readout_fields"]["storage_after_neutralization_h"] == 336
    assert registry.endpoint_metadata("spr_equilibrium_kd")["direction"] == "lower_favorable"
    assert registry.endpoint_metadata(registry.RESIDUAL)["direction"] == "higher_favorable"
