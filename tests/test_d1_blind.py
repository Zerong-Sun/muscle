"""A1 public-side only. No scoring code, secrets or hidden labels."""

import csv
from collections import Counter

import numpy as np
import pytest

from molecular_dynamics.database.frontier.d1.v1 import model
from molecular_dynamics.database.frontier.d1.v2.blind import submit


def test_public_only_and_training_disclosure():
    submit.verify(submit.DEFAULT)
    records = submit.read_public()
    assert Counter(r["task"] for r in records) == {"discovery": 12, "path": 6}
    assert all("b_nm" not in r for r in records)
    assert all("a_nm" not in r for r in records if r["task"] == "path")
    files = {n for n in submit.inputs() if n.startswith("a1/")}
    assert len(files) == 2 and all("/public/" in n for n in files)
    means, trained = submit.models()
    assert len(means) == 12
    assert sorted(trained) == submit.load(submit.DEFAULT / "training_hashes.json")
    with (submit.DEFAULT / "audit.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 216
    for row in rows:
        if row["task"] == "path":
            assert row["status"].startswith("path_")
        else:
            assert row["training_overlap"] == "" and int(row["sampled"]) == 32
            assert row["status"] in ("submitted", "insufficient_changes")
    assert sum(bool(r["training_overlap"]) for r in rows) == 60


def test_direct_generation_matches_original_and_declines_copy():
    means, trained = submit.models()
    case = submit.read_public()[0]
    a = np.asarray(case["a_nm"])
    ids = np.asarray(case["residue_ids"])
    x = model.encode(a, case["sequence"])
    np.testing.assert_array_equal(
        submit.generate(a, case["sequence"], ids, means["G2", 17], 17),
        model.generate(a, x, means["G2", 17], 17),
    )
    row, log = submit.attempt(case, means["G0", 17], 17, trained)
    assert row["prediction_nm"] is None
    assert log["max_changes"] == 0 and log["status"] == "insufficient_changes"
    with pytest.raises(ValueError, match="mapping"):
        submit.generate(a, case["sequence"], ids[::-1], means["G2", 17], 17)


def test_no_artificial_bond_across_gap():
    means, _ = submit.models()
    case = next(
        r
        for r in submit.read_public()
        if r["task"] == "discovery" and (np.diff(r["residue_ids"]) > 1).any()
    )
    a, ids = np.array(case["a_nm"]), np.array(case["residue_ids"])
    cut = np.flatnonzero(np.diff(ids) != 1)[0] + 1
    x = submit.generate(a, case["sequence"], ids, means["G2", 17], 17)
    a[cut:] += 1.0
    y = submit.generate(a, case["sequence"], ids, means["G2", 17], 17)
    np.testing.assert_array_equal(x[:, :cut], y[:, :cut])
    np.testing.assert_allclose(x[:, cut:] + 1.0, y[:, cut:], atol=1e-12)


def test_no_overwriting_archive():
    with pytest.raises(FileExistsError):
        submit.run(submit.DEFAULT)
