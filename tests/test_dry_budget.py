from collections import Counter
from importlib import import_module
from itertools import combinations, permutations
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def budget(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"))
    return import_module("dry_budget")


@pytest.mark.parametrize("groups", [(5,), (1, 1, 1, 1, 1), (2, 2, 1), (3, 2, 1, 1)])
def test_exact_tied_permutations(budget, groups):
    items = [i for i, k in enumerate(groups) for _ in range(k)]
    hist = Counter(sum(x > y for x, y in combinations(row, 2)) for row in set(permutations(items)))
    assert budget._hist(groups) == tuple(hist[i] for i in range(max(hist) + 1))
    k = budget._critical(groups)
    assert sum(hist[i] for i in range(k + 1)) * 20 <= hist.total()
    assert sum(hist[i] for i in range(k + 2)) * 20 > hist.total()


def test_null_and_multiple_choices(budget):
    row = budget._null(5, 100, 567)
    assert row["min_correct"] == 9
    assert row["exact_single"] == pytest.approx(1 / 24)
    assert row["exact_any_five"] == pytest.approx(1 - (23 / 24) ** 5)
    assert row["exact_bonferroni"] <= 0.05


def test_repeatability_and_denominators(budget):
    row = budget._simulate(8, 2, "rounded", 500, 99)
    assert row == budget._simulate(8, 2, "rounded", 500, 99)
    assert 0 < row["tie_share"] < 1
    assert sum(
        row[k + "_comparator"] for k in ["better_than", "equal_to", "worse_than"]
    ) == pytest.approx(1)
    with pytest.raises(ValueError):
        budget._blocked_null(11, 10, 7)
    assert budget._blocked_null(12, 200, 1)["exact_within_group"] <= 0.05


def test_only_observed_ties_omitted(budget):
    wrong, usable = budget._score(np.array([[3, 2, 1]]), np.array([[1, 2, 2]]))
    assert wrong[0] == usable[0] == 2
