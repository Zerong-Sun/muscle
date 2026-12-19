"""Checks for matched structure strata and archived repeat evidence."""

import json
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def review(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("dry_structure_review")


def _labels():
    return {
        i: dict(
            study_id="s" if i < 2 else "t",
            group_id=i // 2,
            family_id="f",
            label_kind="point",
            construct_id=i,
            exact_chain_group=i,
            exposure_ph=1,
            exposure_temperature_c=2,
            exposure_duration_h=3,
            readout_protocol_json="{}",
        )
        for i in range(3)
    }


def test_equal_group_weight_and_incremental_references(review):
    def errors(a, b, c):
        return {0: a, 1: b, 2: c, 3: 999}

    models = dict(
        constant=errors(5, 5, 5),
        conditions=errors(4, 4, 4),
        sequence_only=errors(5, 5, 5),
        conditions_sequence=errors(3, 3, 3),
    )
    for size in review.base.RUNS:
        models[f"esm{size}"] = errors(2, 2, 2)
        models[f"esm{size}_quality"] = errors(2, 2, 6)
        models[f"esm{size}_geometry"] = errors(1, 1, 9)
    result = review._summary(models, _labels())
    assert result["group_macro_mae_pp"]["esm35m_geometry"] == 5
    assert result["paired"]["conditions_given_sequence"]["group_delta_pp"] == -2
    assert result["paired"]["esm150m_vs_sequence"]["group_delta_pp"] == -1
    assert result["paired"]["esm35m_quality"]["group_delta_pp"] == 2
    assert result["paired"]["esm35m_geometry"] == dict(
        model="esm35m_geometry",
        reference="esm35m_quality",
        group_delta_pp=1,
        groups_improved=1,
        groups_tied=0,
        groups=2,
    )


def test_same_study_does_not_establish_same_construct(review):
    labels = _labels()
    overlap = review._overlap({0: labels[0]}, {1: labels[1]})
    assert overlap["study_id"] == overlap["study_condition_readout"] == 1
    assert overlap["construct_id"] == overlap["exact_chain_group"] == 0


def test_repeat_files_do_not_create_repeat_scores(review):
    labels = _labels()
    labels[3] = dict(labels[0], exposure_duration_h=4)
    sources = [
        dict(construct_id=0, source="experimental", role="geometry_available"),
        dict(construct_id=0, source="af2_public_seed_msa", role="experimental_reference_preferred"),
    ]
    result = review._repeats(labels, sources)
    assert result["both_sources_archived"] == result["repeated_constructs"] == 1
    assert result["both_sources_scored"] == result["repeated_construct_condition_cells"] == 0
    assert result["rows_with_both_archived"] == 2


def test_reject_missing_pilot_or_conflicting_chain(review, tmp_path):
    source = dict(
        construct_id=0,
        sequence_sha256="chain",
        coordinate_sha256="coord",
        source="af2_public_seed_msa",
    )
    with pytest.raises(ValueError, match="Incomplete"):
        review._pilot_inventory(tmp_path, {}, [source], {0})
    with pytest.raises(ValueError, match="Conflicting"):
        review._pilot_inventory(tmp_path, {}, [source, dict(source, sequence_sha256="other")], {0})


def test_reject_changed_coordinate(review, tmp_path):
    root = tmp_path / review.PILOTS[0]
    folder = root / "fake-task"
    folder.mkdir(parents=True)
    (folder / "unrelaxed.pdb").write_text("modified")
    source = dict(
        construct_id=0,
        sequence_sha256="chain",
        coordinate_sha256="coord",
        source="af2_public_seed_msa",
    )
    manifest = {"snapshot_manifest_sha256": "snapshot"}
    task = dict(
        construct_id=0,
        sequence_sha256="chain",
        task=folder.name,
        artifacts_sha256={"unrelaxed.pdb": "coord"},
    )
    (root / "pilot_results.json").write_text(json.dumps(dict(manifest, tasks=[task])))
    with pytest.raises(ValueError, match="mismatch"):
        review._pilot_inventory(tmp_path, manifest, [source], {0})


def test_local_archive_when_available(review):
    outputs = ROOT / "outputs"
    pilot = outputs / "alkali-mac-training/structure-qc/formal-pilot"
    if not (pilot / "comparison-esm2-35m/development_predictions.csv").is_file():
        pytest.skip("Local archived predictions unavailable")
    result = review.run_audit(outputs)
    serialized = json.dumps(result, allow_nan=False)
    assert serialized == json.dumps(review.run_audit(outputs), allow_nan=False)
    assert "sequence_sha256" not in serialized
    assert result["overlap"] == dict(
        construct_id=0,
        study_id=3,
        group_id=2,
        family_id=3,
        exact_chain_group=0,
        study_condition_readout=5,
    )
    assert result["repeats"] == dict(
        exact_chains=23,
        repeated_constructs=14,
        cross_study_constructs=0,
        repeated_construct_condition_cells=0,
        both_sources_archived=1,
        rows_with_both_archived=4,
        both_sources_scored=0,
        predicted_coordinate_files=18,
        constructs_with_predictions=14,
        multiple_predicted_files=2,
    )
    for source, counts, deltas in [
        ("matched", (41, 15, 5, 4), (12.87769546, 12.9354754)),
        ("experimental", (18, 7, 5, 4), (11.9259999, 11.93066737)),
        ("predicted", (23, 8, 3, 2), (6.85583521, 7.57430882)),
    ]:
        cohort = result[source]
        assert (
            tuple(cohort["coverage"][k] for k in ["rows", "construct_id", "study_id", "group_id"])
            == counts
        )
        for size, delta in zip(["35m", "150m"], deltas, strict=True):
            pair = cohort["paired"][f"esm{size}_geometry"]
            assert pair["group_delta_pp"] == pytest.approx(delta)
            assert pair["groups_improved"] == pair["groups_tied"] == 0
    selection = result["selection"]
    assert selection["core_only_rows"] == 10
    assert selection["missing"]["coverage"]["rows"] == 21
    assert selection["missing_minus_covered_study_mae_pp"]["conditions"] == pytest.approx(
        16.6251455
    )
    assert result["matched"]["paired"]["conditions"]["group_delta_pp"] == pytest.approx(-25.7548788)
