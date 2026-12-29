"""B4-001/002/003 numerical and safety contracts. Run from this directory."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent / "v2"))
import fixed
from chain import A, B, EDGE, FREE, GATE, X, bounds, initial, model, reference, stream
from paths import bridges


@pytest.mark.parametrize("case", ["twin", "tilt", "high", "blocked"])
def test_forward_reverse_and_exact_support(case):
    m = model(case)
    q, shares, cdf, total = reference(m)
    np.testing.assert_allclose(q[FREE], (m.p @ q)[FREE], atol=1e-12)
    assert np.all(q[A] == 0) and np.all(q[B] == 1)
    assert total > 0 and (np.diff(cdf) >= 0).all()
    assert cdf[11] == 0 and cdf[-1] == pytest.approx(1)
    assert shares.sum() == pytest.approx(1)
    if case == "blocked":
        assert initial(m, True) is None and not shares[:8].any()
    else:
        assert np.all(shares > 0)
    if case == "twin":
        np.testing.assert_allclose(q[GATE], 0.5)
        assert shares[3] > 300 * shares[6]


def test_censoring_is_not_removal():
    assert bounds(0, 12, 12) == (0.0, 1.0)
    low, high = bounds(200, 400, 800)
    assert low < 0.25 and high > 0.75


def test_fixed_length_bridge_never_returns_early():
    m = model("blocked")
    for x in bridges(m, stream(313), n=200):
        assert len(x) == 49
        assert A[x[0]] and B[x[-1]] and FREE[x[1:-1]].all()
        assert (m.p[x[:-1], x[1:]] > 0).all()


def test_invalid_jump_and_unmarked_return_rejected():
    m = model("twin")
    x = initial(m, True)
    fixed.check(m, x, np.array([len(x)]))
    for j in (0, 6):
        y = x.copy()
        y[3] = x[j]
        with pytest.raises(AssertionError):
            fixed.check(m, y, np.array([len(y)]))


def python_paths(params, key, cut, n):
    """Independent scalar PCG64 replay of every edge, rejected trial and step."""
    edges, cdf, dest = params
    rng = np.random.default_rng(key)
    out = []
    trial = steps = 0
    while len(out) < n:
        trial += 1
        idx = int(np.searchsorted(edges, rng.random(), side="right"))
        i = int(GATE[idx] - 13 if cut else EDGE[idx])
        j = i + 13
        back = [i]
        while -6 < X[i] < 0:
            i = dest[i, np.searchsorted(cdf[i], rng.random(), side="right")]
            back.append(i)
        steps += len(back)
        if not A[i]:
            continue
        path = back[::-1] + [j]
        while FREE[j]:
            j = dest[j, np.searchsorted(cdf[j], rng.random(), side="right")]
            path.append(j)
            steps += 1
        if B[j]:
            out.append((trial, path))
    return out, steps


def test_c_matches_scalar_reference(tmp_path):
    fn = fixed.compile_kernel(tmp_path)
    m = model("tilt")
    for i, method in enumerate(fixed.METHODS):
        key = [999, i]
        params = fixed.kernel(m, method)
        cut = method == "cut"
        reference_paths, steps = python_paths(params, key, cut, 40)
        rows, sizes, ids, totals = fixed.draw_batch(fn, params, key, int(cut), size=40)
        assert totals.tolist() == [reference_paths[-1][0], steps]
        assert [
            (j, x[:size].tolist()) for x, size, j in zip(rows, sizes, ids, strict=True)
        ] == reference_paths
