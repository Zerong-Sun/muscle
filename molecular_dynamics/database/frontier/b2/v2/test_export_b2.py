"""Offline integrity checks for the 2026-12-29 B2 v2 handoff."""

from collections import Counter
from pathlib import Path

import export_b2 as b2
import numpy as np
import pyarrow.parquet as pq
import pytest


def test_rebuild(tmp_path):
    audit = b2.export(b2.RESULT, tmp_path)
    assert len(audit) == 10 and all(r["fixed_slots"] == r["scaled_slots"] == 40 for r in audit)
    assert sum(r["shared"] for r in audit) == 58
    for name in ("proposals.parquet", "segments.parquet"):
        new = pq.ParquetFile(tmp_path / name).read()
        original = pq.ParquetFile(b2.RESULT / name).read()
        assert new.equals(original, check_metadata=True)
    name = "export_audit.csv"
    assert (tmp_path / name).read_bytes() == (b2.RESULT / name).read_bytes()
    with pytest.raises(FileExistsError):
        b2.export(b2.RESULT, tmp_path)


def test_ancestry_and_selection():
    p, s = (
        pq.read_table(b2.RESULT / (n + ".parquet")).to_pylist() for n in ("proposals", "segments")
    )
    assert (len(p), len(s), sum(r["frames"] for r in s)) == (640, 197, 1375)
    assert len({r["record_id"] for r in p + s}) == len(p) + len(s)
    assert Counter(r["rejection_reason"] for r in p) == {
        None: 203,
        "clash": 69,
        "duplicate_geometry": 368,
    }
    assert sum(r["fraction"] < 1 for r in p) == 257
    assert len({(r["domain"], r["ca_sha256"]) for r in p if r["valid_structure"]}) == 203
    assert all(
        r["duplicate_target_valid"] for r in p if r["rejection_reason"] == "duplicate_geometry"
    )
    ancestors = {r["record_id"]: r for r in pq.read_table(b2.OLD).to_pylist() + p}
    for r in p + s:
        assert r["source_split"] == "development" and r["split"] == "regression"
        assert r["family"] and r["topology"]
        assert r["valid_structure"] == (r["rejection_reason"] is None)
        assert not any(r[k] for k in ("valid_population", "valid_time", "valid_force"))
        assert r["transition_time_ps"] is None and r["weight"] is None
        parent = ancestors[r["parent_id"]]
        for k in ("root_id", "sequence_hash", "chain", "residue_map", "temperature_K"):
            assert r[k] == parent[k]
    assert {r["scaled_id"] for r in s} == {r["record_id"] for r in p if r["selected"]}
    assert sum(len(r["selections"]) for r in s) == 800
    for r in s:
        assert r["valid_structure"] and r["steps"] == max(c["steps"] for c in r["selections"])
        assert r["frame_steps"] == list(range(20, r["steps"] + 1, 20))
        assert r["selections"] == ancestors[r["scaled_id"]]["selections"]


def test_map_and_dedup():
    pools = {}
    for r in pq.read_table(b2.RESULT / "proposals.parquet").to_pylist():
        path = b2.RESULT / r["data_path"]
        if path not in pools:
            with np.load(path) as data:
                pools[path] = data[r["array_key"]][:, data[r["ca_key"]]]
        assert b2.fingerprint(pools[path][r["offset"]]) == r["ca_sha256"]
    seen = {}
    xyz = np.zeros((3, 3))
    for rid, valid in (("fail", False), ("first", True), ("later", True)):
        b2.remember(seen, "A", xyz, rid, valid)
    b2.remember(seen, "B", xyz, "other_domain", True)
    assert seen["A", b2.fingerprint(xyz)] == ("first", True)
    assert len(seen) == 2


def test_failed_branch(monkeypatch):
    log = dict(
        id=2, velocity_seed=302, stream_seed=3, wall_s=0.8, cpu_s=0.1, steps=0, error="failure"
    )
    monkeypatch.setattr(b2, "read", lambda path: log)
    row = dict(
        id=2, fixed_id="v1", scaled_id="v2/xyz/scaled/2", selections=[dict(arm="scaled", steps=100)]
    )
    out = b2.branch(Path("example"), 3, row, [], {"example/md_02.json": "fixture"})
    assert out["rejection_reason"] == "failure" and out["failure_count"] == 1
    assert not out["valid_structure"] and out["frames"] == 0 and out["data_path"] is None
    assert out["cpu_core_s"] == 0.1 and out["wall_s"] == 0.8
    log.update(steps=200, error="")
    with pytest.raises(ValueError, match="length"):
        b2.branch(Path("example"), 3, row, [], {"example/md_02.json": "fixture"})
