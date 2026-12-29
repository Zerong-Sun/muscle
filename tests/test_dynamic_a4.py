"""A4 invariants using public data only, no network or model downloads."""

import json
import shutil

import numpy as np
import pytest

from molecular_dynamics.database.frontier.a4.v1 import evaluate, groups, lineage, models, run
from molecular_dynamics.database.frontier.a4.v1.prepare import HERE, rows

RELEASE = HERE / "results/2026-12-29/run-01"


def test_replay():
    audit = run.verify(RELEASE)
    assert audit["cross_edges"] == 0 and audit["pairs"] == 36
    assert audit["components"] == 8
    assert audit["attempts"] == 6240 and audit["queries"] == 65
    assert audit["pretraining_exposure"] == "unknown"
    assert audit["confirmed_queries"] == audit["alert_queries"] == 15
    assert audit["failed_controls"] == 0 and audit["blocked_probes"] == 8
    assert sum(int(r["records"]) for r in rows(RELEASE / "lineage.csv")) == 5128
    assert all(
        r["exposure"] == "unknown" for r in rows(RELEASE / "strata.csv") if r["method"] == "esm"
    )


def test_damage_fails_before_scoring(tmp_path):
    folder = tmp_path / "copy"
    shutil.copytree(RELEASE, folder)
    (folder / "predictions.json").write_text("[]")
    with pytest.raises(ValueError, match="predictions.json"):
        run.verify(folder)
    with pytest.raises(FileExistsError):
        run.run(folder)


def test_no_external_feature_fit():
    x = {"train": np.arange(12).reshape((4, 3)), "external": np.ones((2, 3))}
    y = {"train": np.linspace(0.01, 0.1, 4)}
    before = models.ridge(x, y)
    x["external"][:] = np.nan
    assert models.ridge(x, y) == before


def test_graph_transitive_bridge_and_cutoff():
    labels = groups.components("abcd", [("a", "c"), ("b", "c")])
    assert labels["a"] == labels["b"] == labels["c"] != labels["d"]
    meta = dict(
        parent="A",
        uniprot="A",
        topology="1.2.3",
        family="1.2.3.4",
        first_release="2002-12-31",
        role="train",
    )
    assert groups.split({"a": meta}, {"a": "a"}) == {"a"}
    rec = dict(meta, first_release="2003-01-01", role="test")
    with pytest.raises(ValueError, match="leakage"):
        groups.split({"a": meta, "b": rec, "c": meta, "d": meta}, labels)
    with pytest.raises(ValueError, match="cutoff"):
        groups.split({"a": dict(rec, role="train")}, {"a": "a"})


@pytest.mark.parametrize(
    ("field", "value", "label"),
    [
        ("uniprot", "T|P", "protein"),
        ("parent", "X", "parent"),
        ("family", "1.2.3.4", "family"),
        ("sequence", "QRT", "fragment"),
    ],
)
def test_duplicate_rules(field, value, label):
    a = dict(parent="X", uniprot="P", family="1.2.3.4", sequence="SQRTASV")
    b = dict(parent="Y", uniprot="Y", family="1.2.3.5", sequence="GCLK")
    assert groups.reasons(a, b, 0.49, 0.29) == ""
    assert label in groups.reasons(a, dict(b, **{field: value}), 0.49, 0.29)
    assert "structure" in groups.reasons(a, b, 0.50, 0.29)
    assert "identity" in groups.reasons(a, b, 0.49, 0.30)
    assert groups.identity("SQRTASV", "QRT") == (1, 3)


def test_missing_alignment():
    train, index, overlap, _, align = groups.audit()
    assert all(r["nearest"] in train for r in index)
    assert sum(r["cross_split"] for r in overlap) == 20
    with pytest.raises(ValueError, match="missing"):
        groups.graph({r["domain"]: r for r in index}, align[:-1])


def test_bad_parent():
    a = dict(
        root_id="A",
        record_id="root",
        run_id="fit",
        parent_id=None,
        sequence_hash="x",
        parent_structure="A",
    )
    b = dict(
        root_id="B",
        record_id="derived",
        run_id="test",
        parent_id="root",
        sequence_hash="y",
        parent_structure="B",
    )
    with pytest.raises(ValueError, match="ancestry"):
        lineage.check_ancestry([a, b])


def test_rigid_invariance():
    x = np.random.default_rng(9).normal(size=(12, 3))
    y = np.stack([x, x[:, [1, 2, 0]] + np.array([3.0, 9.0, 0.0])])
    np.testing.assert_allclose(models.rmsf(x, y), 0, atol=1e-12)


def test_invalid_budget_stays_in_denominator():
    assert models.refusal(87, 3) == ""
    assert models.refusal(86, 3) == "invalid_geometry"
    assert models.refusal(96, 2) == "insufficient_pairs"
    r = dict(
        component="A",
        valid_frames=90,
        contact_mae=0.1,
        rmsf_mae_nm=0.03,
        confidence=0.7,
        confidence_gap=0.1,
        refusal="",
    )
    result = evaluate.summary(
        [r, dict(r, component="B", contact_mae=0.9, refusal="invalid_geometry")]
    )
    assert result["coverage"] == 0.5 and result["refusal_rate"] == 0.5
    assert result["contact_mae"] == 0.5 and result["accepted_contact_mae"] == 0.1
    assert result["penalized_risk"] == pytest.approx(0.55)


def test_alert_requires_all_three_changes_and_second_seed():
    low = dict(
        domain="A",
        axis="family",
        method="esm",
        temperature_K=320,
        tm_max=0.4,
        contact_mae=0.1,
        confidence=0.7,
        velocity=31901,
    )
    high = dict(low, domain="B", tm_max=0.3, contact_mae=0.2, confidence=0.8)
    assert evaluate.alarm(high, low)
    for field in ("tm_max", "contact_mae", "confidence"):
        assert not evaluate.alarm(dict(high, **{field: low[field]}), low)
    first = [low, high]
    second = [dict(low, velocity=31902), dict(high, velocity=31902, contact_mae=0.08)]
    check = evaluate.confirm(evaluate.shortlist(first), first, second)
    assert len(check) == 1 and check[0]["triggered"] and not check[0]["reproduced"]


def test_training_and_review_velocities_disjoint():
    ledger = rows(groups.INPUT / "simulations.csv")
    seeds = {int(r["seed"]) for r in ledger if r["role"] == "fit"}
    tested = {int(r["velocity"]) for r in rows(RELEASE / "scores.csv")}
    assert seeds == {21901} and tested == {21902, 31901, 31902}
    assert (
        sum(len(p["valid_by_seed"]) for p in json.loads((RELEASE / "predictions.json").read_text()))
        == 195
    )
