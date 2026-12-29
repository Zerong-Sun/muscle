"""Regression tests for support, censoring, leakage, hidden direction and freeze."""

import numpy as np
import pytest

from molecular_dynamics.database.frontier.c4.v1.evaluate import reference
from molecular_dynamics.database.frontier.c4.v1.fit import (
    MissingSupport,
    basis,
    check_support,
    fit_batch,
    valid,
)
from molecular_dynamics.database.frontier.c4.v1.grid import grid
from molecular_dynamics.database.frontier.c4.v1.model import CFG, moments, process, stopped
from molecular_dynamics.database.frontier.c4.v1.predict import check_freeze, digest, write_json


def test_stops_and_censoring():
    labels, _, _ = process("double")
    paths = np.array([[7, 6, 7, 8], [17, 18, 17, 16], [8, 9, 10, 9], [5, 6, 7, 8]])
    end, step = stopped(paths, labels.a | labels.b)
    np.testing.assert_array_equal(end, [6, 18, 9, 5])
    np.testing.assert_array_equal(step, [1, 1, 3, 0])
    cq, cm, elapsed = moments(labels, paths)
    assert cq[7, 6] == cm[7, 8] == cq[17, 18] == cm[17, 18] == 1
    np.testing.assert_allclose(elapsed[paths[:, 0]] / labels.dt, [3, 1, 3, 3])


def test_directed_gap_and_leakage():
    labels, _, _ = process("double")
    forward = np.column_stack((np.arange(18), np.arange(1, 19)))
    edges = np.vstack((forward, forward[:, ::-1]))
    check_support(labels, edges)
    with pytest.raises(MissingSupport, match="route to B"):
        check_support(labels, edges[edges[:, 0] != 11])
    with pytest.raises(MissingSupport, match="A before B"):
        check_support(labels, edges[~((edges[:, 0] == 7) & (edges[:, 1] == 6))])
    with pytest.raises(ValueError, match="withheld"):
        fit_batch(labels, edges)


@pytest.mark.parametrize("name", ["double", "triple", "persistent"])
def test_time_units_history_and_design_rank(name):
    labels, p, mu = process(name)
    q, m = reference(labels, p)
    assert valid(labels, q, m)
    assert (mu >= 0).all() and mu[labels.a].sum() == pytest.approx(1)
    if name == "persistent":
        center = labels.index == 12
        assert np.ptp(q[center]) > 0.3
        assert np.ptp(m[center]) > 1
        for s, t in zip(*np.nonzero(p), strict=True):
            assert labels.index[t] - labels.index[s] == labels.direction[t]
    else:
        np.testing.assert_allclose([q, m], grid(name, 24)[-2:])
    for method in set(labels.methods) - {"conditional"}:
        for task in ("q", "m"):
            phi = basis(labels, task, method)
            assert np.linalg.matrix_rank(phi[~labels.withheld]) == phi.shape[1]


def test_frozen_predictions_cannot_be_changed(tmp_path):
    (tmp_path / "operator.npz").write_bytes(b"v1")
    write_json(tmp_path / "inputs.json", {"protocol": CFG})
    write_json(
        tmp_path / "frozen.json",
        {
            "predictions": digest(tmp_path / "operator.npz"),
            "inputs": digest(tmp_path / "inputs.json"),
        },
    )
    (tmp_path / "operator.npz").write_bytes(b"v2")
    with pytest.raises(ValueError, match="changed"):
        check_freeze(tmp_path)
