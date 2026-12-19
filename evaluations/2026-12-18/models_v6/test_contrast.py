"""Audit invariants and fully out-of-group controls."""

import csv
import json
from collections import Counter
from statistics import mean

import contrast as c
import duckdb
import numpy as np
import pytest


def test_training_only_and_correction():
    with duckdb.connect(str(c.DB), read_only=True) as db:
        rows, parents = c.load_rows(db)
    assert len(rows) == 948 and len(parents) == 9
    assert all(r["split"] == "train" and r["status"] == "development" for r in rows)
    assert not {r["pmid"] for r in rows} & c.OUTSIDE
    screened = [r for r in rows if r["pmid"] not in c.REF | c.INSERT]
    assert len(screened) == 857
    assert sum(r["ma"][2] == r["mb"][2] for r in screened) == 777
    corrected = [r for r in screened if "S2_D" in r]
    assert len(corrected) == 9
    assert sum(not np.isclose(r["S2_D"], r["D"]) for r in corrected) == 4
    assert set(r["pmid"] for r in corrected) == {"31932621"}


def test_coordinate_provenance():
    with duckdb.connect(str(c.DB), read_only=True) as db:
        rows, parents = c.load_rows(db)
    assert {p for _, _, pdbs in parents.values() for p in pdbs} == set(c.META)
    maps = {h: c.map_parent(*v) for h, v in parents.items()}
    assert sum(m["strict"] for m in maps.values()) == 4
    repeated = next(m for m in maps.values() if m["pdb"] == "1ubq")
    assert len(repeated["offsets"]) == 9 and not repeated["strict"]
    row = rows[0]
    swapped = dict(row, ma=row["mb"], mb=row["ma"])
    for x in c.predictors([row, swapped], parents, maps).values():
        np.testing.assert_allclose(x[0], -x[1], atol=1e-12)
    with pytest.raises(ValueError, match="ambiguous"):
        h = row["parent"]
        c.context(parents[h][0], dict(maps[h], offsets=[]), row["ma"])


def test_nested_fit_does_not_consult_held_group():
    rows = [dict(group=k, panel=i, cluster=k, D=float(i)) for i, k in enumerate("ABCDE")]
    x = np.ones((5, 1))
    old_fixed, old_nested, old_selection = c.evaluate(rows, x)
    rows[4]["D"] += 1000.0
    fixed, nested, selection = c.evaluate(rows, x)
    assert old_selection["E"] == selection["E"]
    assert fixed["E"] == pytest.approx(old_fixed["E"] + 1000)
    assert nested["E"] == pytest.approx(old_nested["E"] + 1000)


def test_table_sums_and_baselines():
    outcomes = json.loads((c.HERE / "results.json").read_text())["cohorts"]
    with (c.HERE / "folds.csv").open() as f:
        folds = list(csv.DictReader(f))
    counts = Counter((v["cohort"], v["model"]) for v in folds)
    for name, cohort in outcomes.items():
        for mode, entry in cohort["scores"].items():
            assert counts[name, mode] == cohort["groups"]
            subset = [r for r in folds if (r["cohort"], r["model"]) == (name, mode)]
            assert sum(int(r["comparisons"]) for r in subset) == cohort["n"]
            assert mean(float(r["mae_c"]) for r in subset) == pytest.approx(entry["mae_C"])
            assert mean(float(r["zero_mae_c"]) for r in subset) == pytest.approx(
                cohort["scores"]["zero"]["mae_C"]
            )
