"""Cross-panel acceptance, file lock and fail-closed integrity checks."""

import shutil

import pytest

from molecular_dynamics.database.frontier.c5.v1 import release
from molecular_dynamics.database.frontier.c5.v1.physical import score
from molecular_dynamics.database.frontier.c5.v1.physical.common import read
from molecular_dynamics.database.frontier.c5.v1.replication import review


def test_source_locks_and_official_release():
    release.check_locks()
    assert release.check_handoff() == {
        "conditions": 26,
        "regression_records": 127,
        "state_clock_labels": 0,
        "held_out_experiment": False,
    }
    release.main(False)


def test_corruption_stops_scoring(tmp_path):
    target = tmp_path / "tampered"
    shutil.copytree(score.RAW, target)
    with (target / "runs.csv").open("a") as f:
        f.write("unexpected\n")
    with pytest.raises(ValueError, match="sealing"):
        score.check_inputs(target)


def test_fixed_panel_bound_not_used_when_any_disagreement():
    r = {"blocks": "24", "draws_per_block": "12", "disagreements": "0"}
    assert release.fixed_limit(r, False) == pytest.approx(7.45397868)
    assert release.fixed_limit(r, True) is None
    assert release.fixed_limit({**r, "disagreements": "1"}, False) is None


def test_independent_check():
    review.verify()
    first = {int(r["seed"]) for r in score.rows(score.RAW / "runs.csv")}
    second = {int(r["seed"]) for r in score.rows(review.PANEL / "runs.csv")}
    assert first.isdisjoint(second)
    assert len(second) == 48 * 12
    assert len(score.rows(review.REVIEW / "influence.csv")) == 72
    assert read(review.REVIEW / "decision.json")["valid_state_clock"] is False
    assert not any(
        r["valid_state_clock"] != "False" for r in score.rows(review.REVIEW / "paired.csv")
    )
