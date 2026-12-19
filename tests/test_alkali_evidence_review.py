"""Regression checks for rank reporting, source selection, and model format readers."""

import json
from importlib import import_module
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def review(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "datasets/alkaliprotein"))
    return import_module("audit_alkali_evidence")


def test_ties_and_missing_evidence(review):
    metrics = review.measure([0.3, 0.1 + 0.2, 0.2], [12, 25, 80])
    assert metrics["distinct"] == 2
    assert metrics["pairs"]["among_decided"] == 1
    assert metrics["pairs"]["half_credit"] == pytest.approx(2.5 / 3)
    assert review.measure([1, 2, 3], [44, 44, 44])["pairs"] is None
    assert review.concordance(0, 5, 5)["among_decided"] is None
    assert review.concordance(0, 0, 0)["all_strict"] is None
    with pytest.raises(ValueError):
        review.concordance(4, 2, 5)
    with pytest.raises(ValueError):
        review.measure([0.1, float("nan")], [1, 2])


def test_no_posthoc_gate_across_features(review):
    group = [
        dict(length=90, retention_percent=i, sequence_score=0.01, asn=5 - i, asn_count=1)
        for i in range(4)
    ]
    panel = review.affinity.condition_verdict(group)
    assert panel["below_legacy_heuristic"]
    assert panel["comparisons"]["sequence_score"]["spearman"] is None
    assert panel["comparisons"]["asn"]["spearman"] == -1
    group[0]["length"] += 1
    assert review.affinity.condition_verdict(group)["one_residue_ceiling"] is None


def test_filter_direct_observations(review):
    point = dict(
        evidence_role="direct", label_kind="point", unit="percent", value="0", duplicate_of=""
    )
    assert review.affinity.direct_point(point)
    for change in (
        {"duplicate_of": "earlier"},
        {"evidence_role": "conflict"},
        {"label_kind": "interval"},
        {"value": "nan"},
        {"unit": "mg"},
    ):
        assert not review.affinity.direct_point(point | change)


def test_two_sided_interval_and_scenario(review, monkeypatch):
    stats = review.diagnostics
    monkeypatch.setattr(stats, "BOOTSTRAP", 150)
    x, y = [0, 1] * 10, [1, 0] * 10
    result = stats.paired_auc_gap(x, y, y)
    assert result["delta_auc"] == -1 and result["excludes_zero"]
    assert stats.paired_auc_gap(x, y, [1] * len(y)) is None
    monkeypatch.setattr(stats, "PARENTS", {})
    block = stats.ph_block(naoh_molar=0.2)
    assert block["target_ph"] == round(stats.naoh_ph(0.2), 3)
    assert block["naoh_molar"] == 0.2
    with pytest.raises(ValueError):
        stats.ph_block(12, naoh_molar=0.1)


def test_model_reader_separates_sources_and_hides_identifiers(review):
    reader = import_module("audit_model_outputs")
    data = [
        ">private, score=1.1, global_score=1.2, designed_chains=[]",
        "AA/CC",
        ">T=0.3, sample=1, score=0.5, global_score=0.8",
        "AA/",
        "CC",
    ]
    result = reader.audit_fasta(data, "ProteinMPNN")
    assert result["roles"] == {"input": 1, "sample": 1}
    assert result["distinct_sequence_strings"] == 1
    assert result["means_by_role"]["sample.global_score"] == 0.8
    assert "private" not in json.dumps(result)
    assert "AA/CC" not in json.dumps(result)
    mask = reader.audit_fasta([">private_rank1|orig=3|esm_ll=-2|ppl=1.5", "AA"], "MaskRGNN")
    assert mask["alkali_retention"] is None
    assert mask["means_by_role"] == {"sample.ppl": 1.5}


@pytest.mark.parametrize(
    "data",
    [
        [],
        ["AB"],
        [">x|ppl=1.0"],
        [">x|ppl=1.2", "A//C"],
        [">x|ppl=nan", "AA"],
        [">x|ppl=0.1", "AA"],
        [">x|ppl=1|ppl=2", "AA"],
        [">x, score=1", "AA"],
    ],
)
def test_model_reader_rejects_bad_input(review, data):
    with pytest.raises(ValueError):
        import_module("audit_model_outputs").audit_fasta(data, "MaskRGNN")


@pytest.mark.parametrize("fields", ["T=, sample=1", "T=2, sample=", "T=nan, sample=3"])
def test_invalid_mpnn_fields(review, fields):
    reader = import_module("audit_model_outputs")
    with pytest.raises(ValueError):
        reader.audit_fasta([f">{fields}, score=1, global_score=1", "A"], "ProteinMPNN")


def test_archives_and_syn_bli_when_available(review):
    if not (review.OUTPUTS / "alkali-score-panel/als/index.html").is_file():
        pytest.skip("Requires the local historical review bundle")
    data = review.run_audit()
    assert data["legacy"]["identical_links"] == 245
    assert data["protein_a"]["direction_flags"] == 29
    assert data["protein_a"]["strict_from_printed_scores"] == 28
    assert data["protein_l"]["metrics"]["M1_component"]["all"]["tied"] == 54
    assert data["direct_panels"]["anti_human_growth_hormone_vhh"]["measurements"] == 27
    ch1 = data["synthetic_bli"]["synthetic_tpr_ch1_affinity"]
    assert ch1["as_recorded"]["comparisons"]["M2"]["metrics"] is None
    assert ch1["nominal_ph_sensitivity"]["comparisons"]["max"]["pairs"]["correct"] == 34
    assert data["sites"]["lu"]["deamidation"]["all_131_mabs"]["sites"] == 753
    assert sum(v["with_sequence"] for v in data["sites"]["chain_linkage"].values()) == 74
    json.dumps(data, allow_nan=False)
