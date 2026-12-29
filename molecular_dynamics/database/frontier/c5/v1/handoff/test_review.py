from itertools import combinations

import pytest

from molecular_dynamics.database.frontier.c5.v1.handoff import review


def trial():
    groups = []
    for fit in combinations(range(5), 2):
        ok = fit == (2, 4)
        groups.append(
            dict(
                fit="|".join(map(str, fit)),
                held_out="|".join(str(j) for j in range(5) if j not in fit),
                unstable="",
                original=str(fit == (0, 1)),
                rejected="" if ok else "lag8",
                passes_all=str(ok),
            )
        )
    return groups


def test_exploratory_does_not_replace_original():
    splits = trial()
    assert review.resplits(splits) == ["2|4"]
    splits[0]["original"] = "False"
    with pytest.raises(ValueError, match="original"):
        review.resplits(splits)


def test_reject_reused_replicas_and_missing_split():
    splits = trial()
    with pytest.raises(ValueError, match="missing"):
        review.resplits(splits[:-1])
    splits[0]["held_out"] = "1|2|3"
    with pytest.raises(ValueError, match="leakage"):
        review.resplits(splits)


def test_time_scope_and_exit_labels():
    records, _ = review.metadata()
    observed = next(r for r in records if r["valid_time"])
    with pytest.raises(ValueError, match="clock"):
        review.summarize([dict(observed, time_scope="transition")])
    with pytest.raises(ValueError, match="labels"):
        review.summarize([dict(observed, exit_state="B")])
    details, _ = review.cases(records)
    assert sum(r["a2_within_segment"] for r in details) == 2
    assert sum(r["exit_eligible_records"] for r in details) == 0


def test_reject_changed_archive(tmp_path):
    f = tmp_path / "metadata"
    f.write_bytes(b"changed")
    with pytest.raises(ValueError, match="changed"):
        review.checked(f, review.sha(b"earlier"))
