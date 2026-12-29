"""Independent spot checks against the frozen MD archives."""

from collections import Counter, defaultdict
from hashlib import sha256

import numpy as np
import pytest

from molecular_dynamics.database.frontier.a2.v1 import sources


@pytest.fixture(scope="module")
def index():
    rows = list(sources.records())
    by_id = {row["record_id"]: row for row in rows}
    assert len(by_id) == len(rows)
    return by_id


def test_inputs_and_lineage(index):
    inputs = set(sources.inputs())
    assert all(p.is_file() for p in inputs)
    for r in index.values():
        assert sources.ROOT / r["run_log"] in inputs
        assert sources.ROOT / r["data_path"] in inputs
        assert r["sequence_hash"] == sha256(r["sequence"].encode()).hexdigest()
        assert len(r["residue_map"]) == len(r["sequence"])
        assert not r["valid_population"] and not r["valid_force"]
        if parent := r["parent_id"]:
            assert index[parent]["root_id"] == r["root_id"]
            assert index[parent]["sequence_hash"] == r["sequence_hash"]
            assert index[parent]["temperature_K"] == r["temperature_K"]
    assert {r["root_id"] for r in index.values()} == {
        "villin",
        "1e8rA00",
        "1ha8A00",
        "1kloA01",
        "1kwgA03",
        "1gcyA02",
    }


def test_contact_offsets(index):
    rows = [r for r in index.values() if r["kind"] == "contacts"]
    assert len(rows) == 125
    with np.load(sources.OBS / "observations.npz") as z:
        contacts = dict(z)
    for r in rows:
        _, domain, temp, replica = r["run_id"].split("/")
        bits = contacts[domain + "_bits"]
        start = r["offset"]
        actual = bits.reshape(-1, bits.shape[-1])[start : start + r["frames"]]
        expected = bits[(320, 348, 379, 413, 450).index(int(temp)), int(replica)]
        np.testing.assert_array_equal(actual, expected)
        assert int(temp) == r["temperature_K"]
        assert r["frame_steps"] == list(range(400))
        assert r["coordinate_unit"] is None and r["save_interval_ps"] == 1000
        assert not r["valid_structure"] and not r["valid_time"]


def test_accounting_once_and_pool_filter(index):
    rows = list(index.values())
    assert Counter(r["kind"] for r in rows) == {
        "contacts": 125,
        "preparation": 5,
        "reference": 12,
        "run": 144,
        "candidate": 2820,
        "placed": 723,
        "pilot": 576,
        "segment": 723,
    }
    charged = [r for r in rows if r["wall_s"] is not None]
    assert len(charged) == len({r["run_id"] for r in charged}) == 161
    assert sum(r["wall_s"] for r in charged) == pytest.approx(3138.0885234219116)
    for row in rows:
        if row["kind"] == "run":
            assert row["rejection_reason"] == "local_four_metrics"
            assert not row["valid_structure"] and not row["continuous"]
        if row["kind"] == "candidate":
            assert row["valid_structure"] == (row["rejection_reason"] is None)
            assert not row["valid_time"]
    assert sum(r["rejection_reason"] == "pool_screen" for r in rows) == 382


def test_isolated_clocks_and_saved_steps(index):
    by_run = defaultdict(float)
    for row in index.values():
        if row["kind"] == "segment":
            by_run[row["run_id"]] += row["weight"]
            parent = index[row["parent_id"]]
            if row["source"] == "internal":
                assert parent["kind"] == "pilot" and not parent["valid_time"]
                assert parent["frames"] == 1
                assert parent["frame_steps"][0] < row["frame_steps"][0]
                assert parent["velocity_seed"] == row["velocity_seed"]
                parent = index[parent["parent_id"]]
            assert parent["kind"] == "placed" and not parent["valid_time"]
            assert row["frame_steps"][0] > 0
        assert row["valid_time"] == (row["kind"] in ("segment", "reference"))
        if row["valid_time"]:
            assert row["continuous"] and row["bias"] == "unbiased"
            dt = np.diff(row["frame_steps"]) * row["timestep_ps"]
            np.testing.assert_allclose(dt, row["save_interval_ps"])
    assert len(by_run) == 144
    np.testing.assert_allclose(list(by_run.values()), 1)
    # The 40-step pilot and the new structure at t=0 are both excluded.
    sample = index["internal/1ha8A00/adaptive/0/md"]
    assert sample["frame_steps"] == [116, 192, 268, 344, 420]
    assert index[sample["parent_id"]]["frame_steps"] == [40]
    assert sample["velocity_seed"] == 220011
    assert index["generation/villin/four_19001/1/md"]["frame_steps"] == [600, 700, 800, 900, 1000]
    assert index["internal/villin/ns_stock_202"]["offset"] == 20
