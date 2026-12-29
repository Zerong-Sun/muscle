"""No evaluator key or private input is required by this test suite."""

import json

import numpy as np
import pytest

from molecular_dynamics.database.frontier.a4.v1.sealed import run


def test_ungapped_shifts_and_terminal_truncation():
    x = "ACDEFGHIKLMNPQRSTVWY"
    for y in (x[5:], "M" + x, x[:-6]):
        assert run.ungapped(x, y)
        assert run.ungapped(y, x)
    assert not run.ungapped("A" * 25, "G" * 30)


def test_insertion_and_parent_independent_of_pdb():
    pytest.importorskip("Bio")
    aligner = run.local_aligner()
    x = "ACDEFGHIKLMNPQRSTVWY" * 3
    y = x[:30] + "PPG" + x[30:]
    assert run.gapped(x, y, aligner)
    a = run.Chain("test1", {"parent"}, x, x, np.zeros((len(x), 3)))
    b = run.Chain("test2", {"parent"}, y, y, np.zeros((len(y), 3)))
    signal = run.signals(a, b, aligner, {})
    assert signal["accession"] and signal["gapped"]
    assert not (signal["parent"] or signal["exact"] or signal["containment"])


def test_earlier_revision_bounds_date_but_late_revision_does_not_prove_novelty():
    assert run.date_bound("31-DEC-02")
    assert run.date_bound("01-JAN-89")
    assert not run.date_bound("01-JAN-03")
    with pytest.raises(ValueError):
        run.date_bound("00-JAN-03")


def test_linked_sources_are_indivisible():
    assert run.propagate(5, [(1, 0), (2, 1), (3, 4)], {0}) == (2, 3)
    assert run.propagate(5, [(0, 1), (1, 2), (3, 4)], set()) == (2, 0)


def test_compare_counts_cases_once_and_checks_all_sides(monkeypatch):
    cases = [["a1", "b1"], ["a2", "b2"]]
    monkeypatch.setattr(run, "local_aligner", lambda: None)
    monkeypatch.setattr(run, "signals", lambda *args: {"gapped": False})
    tm = {("b1", "p1"): 0.50, ("b1", "p2"): 0.53, ("a1", "b2"): 0.52}
    monkeypatch.setattr(run, "structure", lambda x, y: tm.get((x, y), 0.0))
    n, rows = run.compare(cases, ["p1", "p2"])
    assert n == 12
    assert rows[1]["direct"]["tm"] == 1
    assert rows[1]["flagged_including_transitive"] == 2
    assert rows[2]["flagged_including_transitive"] == 0


def test_nan_coordinate_rejected():
    with pytest.raises(ValueError, match="coordinate"):
        run.Chain("model", set(), "ACDEFG", "ACDEFG", np.full((6, 3), np.nan))


def test_public_input_and_aggregate_validation():
    assert len(run.reference_domains()) == 10
    d = json.loads(run.REPORT.read_bytes())
    run.validate(d)
    assert d["comparisons"] == 2184
    assert d["zero_shot_eligible"] == 0
    assert d["pretraining_unknown"] == d["blind_cases"] == 12
    assert d["blind_sources"]["verified_post_cutoff"] == 0
    d["input_sha256"].clear()
    with pytest.raises(ValueError, match="input"):
        run.validate(d)


@pytest.mark.parametrize("field", ["post_cutoff", "zero_shot", "impossible_count"])
def test_unknown_exposure_stays_unknown(field):
    d = json.loads(run.REPORT.read_bytes())
    if field == "post_cutoff":
        d["blind_sources"]["verified_post_cutoff"] = 1
    elif field == "zero_shot":
        d["zero_shot_eligible"] = 1
    else:
        d["screening"][0]["direct"]["tm"] = 13
    with pytest.raises(ValueError):
        run.validate(d)


def test_cutoff_needs_both_active_sources():
    from molecular_dynamics.database.frontier.a4.v1.sealed import dates

    early = {"one", "two"}
    current = early | {"three", "four"}
    assert dates.label({"one", "two"}, early, current) == "pre"
    assert dates.label({"three", "four"}, early, current) == "post"
    assert dates.label({"one", "three"}, early, current) == "mixed"
    assert dates.label({"four", "missing"}, early, current) == "unknown"
    d = json.loads(dates.REPORT.read_bytes())
    dates.validate(d)
    d["eligible_for_unseen_claim"] = d["cases"]["post"]
    with pytest.raises(ValueError):
        dates.validate(d)


def test_sequence_counts_are_a_union_not_a_sum(monkeypatch):
    from molecular_dynamics.database.frontier.a4.v1.sealed import sequence

    monkeypatch.setattr(run, "local_aligner", lambda: None)
    monkeypatch.setattr(
        run, "signals", lambda x, *args: dict(ungapped=x in {0, 1}, gapped=x in {1, 2})
    )
    counts = sequence.sequence_flags([[0, 0], [1, 1], [2, 2], [3, 3]], ["reference"])
    assert counts == {"both": 1, "either": 3, "gapped": 2, "ungapped": 2}
    recorded = json.loads(run.REPORT.with_name("sequence.json").read_bytes())
    d = json.loads(run.REPORT.read_bytes())["screening"][1]["direct"]
    assert recorded["either"] + recorded["both"] == d["ungapped"] + d["gapped"]
    assert recorded["either"] <= d["any"]
