"""CPU-only checks for the D1 all-atom replay. No OpenMM import or MD rerun."""

import json
from collections import Counter

import numpy as np
import pytest

from molecular_dynamics.database.frontier.d1.replay_check import compare_outputs
from molecular_dynamics.database.frontier.d1.v2.physical import review, simulate

BASE = review.HERE / review.ID
RESULTS = BASE / "results"


def test_frozen_predictions_reject_modified_archive(tmp_path):
    (tmp_path / "predictions.npz").write_bytes(b"changed")
    (tmp_path / "freeze.json").write_text(json.dumps({"predictions_sha256": "0" * 64}))
    with pytest.raises(ValueError, match="checksum"):
        simulate.frozen(tmp_path)


def test_no_resampling_or_scoring_of_failed_frames():
    coords = np.ones((review.COUNT, 6, 3))
    coords[0] = np.nan
    for subset in (coords, coords[1:]):
        errors, passed = review.observe(None, None, subset)
        assert np.isnan(errors).all() and passed is None


def test_replay_rejects_wrong_random_stream_and_false_validity():
    row = dict(
        model_seed=17,
        integrator_seed=12,
        velocity_seed=100012,
        stage="md",
        status="ok",
        ca_valid=1,
        geometry_alert=0,
        heavy_bond_max_abs_nm=0.07,
        nonbonded_heavy_min_nm=0.27,
        potential_kj_mol=1000.0,
    )
    x = np.array([[0.0, 0.0, 0.0], [0.38, 0.0, 0.0], [0.5, 0.33, 0.0]])
    ca = np.arange(3)
    with pytest.raises(ValueError, match="Unpaired"):
        review.validate_frame(row, 13, x, ca, x)
    with pytest.raises(ValueError, match="diagnostic"):
        review.validate_frame(row, 12, x, ca, x)
    assert review.validate_frame({**row, "geometry_alert": 1}, 12, x, ca, x) == "warning"
    with pytest.raises(ValueError, match="failure"):
        review.validate_frame({**row, "status": "failed", "error": "mock"}, 12, x, ca, x)


def test_bootstrap_and_fold_balance():
    folds = json.loads((review.OLD / "split.json").read_text())
    point, boot = review.weights(tuple(tuple(f["test"]) for f in folds.values()))
    assert boot.shape == (10000, 10)
    np.testing.assert_allclose(boot.sum(1), 1)
    for i, d in enumerate(review.DOMAINS):
        weight = 0.125 if d in ("1kwgA03", "1gcyA02") else 0.25
        assert point[2 * i : 2 * i + 2].sum() == pytest.approx(weight)
    np.testing.assert_allclose(boot.mean(0), point, atol=0.01)


def test_coverage_and_geometry():
    rows = review.load_table(RESULTS / "frames.csv")
    seen = {(x["domain"], x["arm"], int(x["frame"]), x["stage"]): x for x in rows}
    assert len(seen) == len(rows) == 400
    md = [r for r in rows if r["stage"] == "md"]
    assert Counter(x["arm"] for x in md) == dict.fromkeys(review.ARMS, 20)
    assert Counter(x["state"] for x in md) == {"failure": 11, "warning": 4, "valid": 85}
    for x in md:
        prev = seen[x["domain"], x["arm"], int(x["frame"]), "minimized"]
        assert (prev["state"] == "warning") == (x["state"] != "valid")
    scores = review.load_table(RESULTS / "intervals.csv")
    main = [
        r
        for r in scores
        if r["candidate"] == "G2-correlated"
        and r["stage"] == "md"
        and r["scope"] == "all"
        and r["baseline"] == "G2"
    ]
    assert len(main) == 5
    for row in main:
        if row["metric"] == "invalid_fraction":
            assert float(row["mean"]) == pytest.approx(0.0625)
            assert float(row["lo95"]) <= 0 <= float(row["hi95"])
        else:
            assert not (row["mean"] or row["lo95"] or row["hi95"])


def test_all_replay_tables_reproduce(tmp_path):
    manifest = json.loads((RESULTS / "manifest.json").read_text())
    dest = tmp_path / "results"
    assert review.report(BASE, dest) == manifest["sources"]
    metrics = {prefix + m for m in review.assess.PRIMARY for prefix in ("", "low_", "high_")}
    compare_outputs(
        RESULTS,
        dest,
        manifest["files"],
        {"intervals.csv": {"mean", "lo95", "hi95"}, "domains.csv": metrics},
        manifests={"manifest.json"},
    )
