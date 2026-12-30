"""Verify frozen files, all full paths and the recomputed production checks."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE / "v2"), str(HERE / "v3")]

import fixed as f
import production as prod
from run import OUT as FIRST


def read(path):
    with path.open() as h:
        return list(csv.DictReader(h))


def ledger(m, table):
    vals = table["nodes"].combine_chunks()
    counts = np.diff(vals.offsets.to_numpy())
    g = f.check(m, vals.values.to_numpy(), counts)
    np.testing.assert_array_equal(counts - 1, table["length"].to_numpy())
    np.testing.assert_array_equal(f.Y[g], table["gate_y"].to_numpy())
    return g


def check_shots(path):
    rows = read(path)
    for r in rows:
        a, b, u, n = [int(r[k]) for k in ("a", "b", "unresolved", "n")]
        assert a + b + u == n
        lo, hi = f.chain.bounds(b, u, n)
        np.testing.assert_allclose([lo, hi], [float(r[k]) for k in ("low95", "high95")])
        assert str(lo >= 0.35 and hi <= 0.65) == r["candidate"]
    return np.array(
        [
            sum(r["candidate"] == "True" for r in rows if r["y"] == str(y) and r["tick"] == "512")
            == 2
            for y in range(-6, 7)
        ]
    )


def audit():
    for row in (HERE / "SHA256SUMS").read_text().splitlines():
        digest, name = row.split("  ", 1)
        assert prod.digest(HERE / name) == digest, name
    check_shots(FIRST / "shots.csv")
    table = pq.read_table(FIRST / "paths.parquet")
    assert len(table) == sum(int(r["paths"]) for r in read(FIRST / "scores.csv"))
    for name in f.chain.CASES:
        m = f.chain.model(name)
        part = table.filter(np.array(table["case"].to_pylist()) == name)
        g = ledger(m, part)
        np.testing.assert_array_equal(f.LANE[g], part["lane"].to_numpy())
    for cid, case in enumerate(f.CASES):
        m = f.chain.model(case)
        _, gate, law, _ = f.chain.reference(m)
        for mid, method in enumerate(f.METHODS):
            root = f.OUT / f"{case}-{method}"
            eligible = check_shots(root / "shots.csv")
            raw = pq.read_table(root / "paths.parquet")
            g = ledger(m, raw)
            assert len(raw) == f.NREP * f.SIZE
            assert np.all(np.bincount(raw["replicate"].to_numpy()) == f.SIZE)
            inputs = raw.select(["replicate", "length", "gate_y"]).to_pylist()
            for r, value in zip(inputs, f.LANE[g], strict=True):
                r["lane"] = int(value)
            batches = [{k: float(v) for k, v in d.items()} for d in read(root / "batches.csv")]
            f.chain.ROOT = f.ROOT
            report = f.score(inputs, batches, gate, law, eligible, case, method, (cid, 91, mid))
            receipt = read(root / "score.csv")[0]
            assert receipt["case"] == case and receipt["method"] == method
            np.testing.assert_allclose(
                [report[k] for k in ("tv", "ks", "tv95", "ks95")],
                [float(receipt[k]) for k in ("tv", "ks", "tv95", "ks95")],
            )
            tv = np.abs(np.bincount(g - f.GATE[0], minlength=13) / len(g) - gate).sum() / 2
            assert str(bool(report["full_pass"] and tv <= 0.04)) == receipt["pass_all"]
    high = f.chain.model("high")
    summary = json.loads((prod.OUT / "summary.json").read_text())
    for i, arm in enumerate(prod.ARMS):
        folder = prod.OUT / arm
        saved = summary["rows"][arm]
        assert saved["sha256"] == prod.digest(folder / "paths.parquet")
        eligible = check_shots(folder / "shots.csv")
        measured = prod.evaluate(high, f, folder / "paths.parquet", eligible, i)
        for key, value in measured.items():
            np.testing.assert_allclose(value, saved[key], rtol=1e-11, atol=1e-13)
        batches = read(folder / "batches.csv")
        assert len(batches) == prod.BATCHES
        for key in ("attempts", "steps"):
            assert sum(int(r[key]) for r in batches) == saved[key]
        raw = pq.ParquetFile(folder / "paths.parquet")
        for j, b in enumerate(batches):
            col = raw.read_row_group(j, columns=["trial"])
            assert col["trial"][-1].as_py() == int(b["attempts"])
    for key, ratio in summary["ratios"].items():
        a, b = key.split("_over_")
        assert summary["rows"][a]["passed"] and summary["rows"][b]["passed"]
        assert summary["rows"][a]["cold_s"] / summary["rows"][b]["cold_s"] == ratio
    print("All B4 path ledgers checked, including fixed-yield and production gates.")


if __name__ == "__main__":
    audit()
