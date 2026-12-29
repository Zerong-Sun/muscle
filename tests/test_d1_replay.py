"""A portable replay must still reject edited archives and changed decisions."""

import hashlib

import numpy as np
import pytest

from molecular_dynamics.database.frontier.d1.replay_check import (
    compare_outputs,
    compare_prediction,
)


def test_roundoff_allowed_only_in_new_continuous_cells(tmp_path):
    archive, replay = tmp_path / "archive", tmp_path / "replay"
    archive.mkdir()
    replay.mkdir()
    source, dest = archive / "scores.csv", replay / "scores.csv"
    source.write_text("mean,pass\n0.1,1\n")
    hashes = {source.name: hashlib.sha256(source.read_bytes()).hexdigest()}

    def compare():
        compare_outputs(archive, replay, hashes, {source.name: {"mean"}})

    dest.write_text("mean,pass\n0.10000000000000002,1\n")
    compare()
    source.write_bytes(dest.read_bytes())
    with pytest.raises(AssertionError):
        compare()
    source.write_text("mean,pass\n0.1,1\n")
    for row in ("0.1,0", "0.1,1.0000000000000002", "0.10001,1", "nan,1", ",1"):
        dest.write_text(f"mean,pass\n{row}\n")
        with pytest.raises(AssertionError):
            compare()


def test_prediction_keeps_discrete_waits_and_missing_values():
    expected = {"hazard": 0.1, "wait90": [1, 7], "missing": None}
    compare_prediction(expected, dict(expected, hazard=0.10000000000000002))
    for change in ({"wait90": [1, 8]}, {"missing": 0}, {"hazard": float("inf")}):
        with pytest.raises(AssertionError):
            compare_prediction(expected, expected | change)


def test_event_data_ignore_compression_only(tmp_path):
    archive, replay = tmp_path / "archive", tmp_path / "replay"
    archive.mkdir()
    replay.mkdir()
    data = np.array([[2, 1]], dtype=np.int16)
    source, dest = archive / "events.npz", replay / "events.npz"
    np.savez_compressed(source, events=data)
    hashes = {source.name: hashlib.sha256(source.read_bytes()).hexdigest()}
    np.savez(dest, events=data)
    compare_outputs(archive, replay, hashes, {})
    for other in (data + 1, data.astype(np.int32), data.ravel()):
        np.savez(dest, events=other)
        with pytest.raises(AssertionError):
            compare_outputs(archive, replay, hashes, {})
