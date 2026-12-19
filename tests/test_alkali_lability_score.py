"""The alkali lability score stays inside (0, 10) for every residue and bond."""

import math
from importlib import import_module
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"


@pytest.fixture
def score(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return import_module("alkali_lability_score")


def test_curve_anchors_stay_away_from_the_ends(score):
    assert score.lability_score(0.96) == pytest.approx(9.0)
    assert score.lability_score(455) == pytest.approx(1.0)
    assert score.lability_score(1e-6) < 10
    assert score.lability_score(1e6) > 0


def test_every_residue_and_bond_is_inside_the_open_interval(score):
    sequence = "ACDEFGHIKLMNPQRSTVWY" * 2
    result = score.score_chain(sequence)
    assert len(result["residues"]) == len(sequence)
    assert len(result["bonds"]) == len(sequence) - 1
    for row in [*result["residues"], *result["bonds"]]:
        assert 0 < row["sequence_score"] < 10
        assert 0 < row["structure_score"] < 10
        assert 0.01 <= score.display_bfactor(row["structure_score"]) <= 9.99


def test_fast_asparagine_outranks_a_plain_residue_without_reaching_ten(score):
    result = score.score_chain("GSNGAA")
    asparagine = result["residues"][2]
    alanine = result["residues"][4]
    assert asparagine["half_life_days"] == pytest.approx(0.96)
    assert alanine["basis"] == "no_deamidation_or_isomerization_entry"
    assert asparagine["sequence_score"] > alanine["sequence_score"]
    assert asparagine["sequence_score"] < 10
    outgoing = next(row for row in result["bonds"] if row["motif"] == "NG")
    assert outgoing["scissile_context"] is True
    assert outgoing["sequence_score"] == pytest.approx(
        max(result["residues"][2]["sequence_score"], result["residues"][3]["sequence_score"])
    )


def test_close_aimed_geometry_raises_the_score(score):
    plain = score.score_chain("ANGA")
    adjusted = score.score_chain("ANGA", {2: {"distance_a": 3.2, "attack_angle_deg": 107}})
    distant = score.score_chain("ANGA", {2: {"distance_a": 12.0, "attack_angle_deg": 107}})
    assert adjusted["residues"][1]["structure_score"] > plain["residues"][1]["sequence_score"]
    assert distant["residues"][1]["structure_factor"] == pytest.approx(1, abs=1e-3)
    assert score.structure_factor(3.2, 170) > score.structure_factor(3.2, 107)


def test_bonded_successor_nitrogen_and_retardation_slow_the_asparagine(score):
    close = {"distance_a": 3.2, "attack_angle_deg": 107}
    free = score.score_chain("ANGA", {2: close})["residues"][1]
    shielded = score.score_chain("ANGA", {2: {**close, "successor_nitrogen_bonded": True}})
    shielded = shielded["residues"][1]
    assert shielded["structure_factor"] == 1.0
    assert shielded["structure_score"] < free["structure_score"]
    assert shielded["structure_score"] == pytest.approx(shielded["sequence_score"])
    slowed = score.score_chain("ANGA", {2: {"retardation_factor": 100.0}})["residues"][1]
    assert slowed["structure_score"] < slowed["sequence_score"]
    assert 0 < slowed["structure_score"]
    with pytest.raises(ValueError):
        score.score_chain("ANGA", {2: {"retardation_factor": 0.5}})


def test_protein_score_is_the_normalized_residue_sum(score):
    short = score.score_chain("GSNGAA")
    repeated = score.score_chain("GSNGAA" * 3)
    short_score = score.protein_lability(short)
    repeated_score = score.protein_lability(repeated)
    values = [row["sequence_score"] for row in short["residues"]]
    assert short_score["residue_count"] == 6
    assert short_score["protein_score"] == pytest.approx(sum(values) / 6)
    assert repeated_score["protein_score"] == pytest.approx(short_score["protein_score"])
    assert short_score["residue_sum"] * 3 == pytest.approx(repeated_score["residue_sum"])
    adjusted = score.score_chain("ANGA", {2: {"distance_a": 3.2, "attack_angle_deg": 107}})
    assert (
        score.protein_lability(adjusted, field="structure_score")["protein_score"]
        > (score.protein_lability(adjusted)["protein_score"])
    )


def test_rate_sum_ignores_inert_padding_while_the_mean_does_not(score):
    short = score.score_chain("GSNGASGI")
    padded = score.score_chain("GSNGASGI" + "A" * 120)
    short_rate = score.protein_rate_sum(short)
    padded_rate = score.protein_rate_sum(padded)
    assert short_rate["rate_sum_per_day"] == pytest.approx(padded_rate["rate_sum_per_day"])
    assert short_rate["expected_events"] == pytest.approx(padded_rate["expected_events"])
    assert padded_rate["coverage"] < short_rate["coverage"]
    assert score.protein_lability(padded)["protein_score"] < score.protein_lability(short)[
        "protein_score"
    ]


def test_rate_sum_counts_only_residues_a_rule_reaches(score):
    scored = score.score_chain("GSNGASGI")
    rate = score.protein_rate_sum(scored)
    assert rate["covered_units"] == 1
    assert rate["rate_sum_per_day"] == pytest.approx(math.log(2) / 0.96)
    assert rate["expected_events"] == pytest.approx(1 - 0.5 ** (1 / 0.96))
    faster = score.protein_rate_sum(scored, contact_days=10.0)
    assert faster["expected_events"] > rate["expected_events"]
    with pytest.raises(ValueError):
        score.protein_rate_sum(scored, contact_days=0)


def test_bfactor_rounding_cannot_print_zero_or_ten(score):
    assert score.display_bfactor(0.001) == 0.01
    assert score.display_bfactor(9.999) == 9.99
    assert score.display_bfactor(score.lability_score(0.96)) == 9.0
