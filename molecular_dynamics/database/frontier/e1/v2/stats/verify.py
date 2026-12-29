"""Offline recheck of archived smoke logs and the float32 transport boundary."""

import csv
import io
import json
import sys
from pathlib import Path

import numpy as np

from . import _FLAG, _repair, cpu
from .__main__ import cases

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results/2026-12-29/E1/T01"
V1 = HERE.parents[1] / "v1"
sys.path.insert(0, str(V1))
from metrics import _geometry, _observables  # noqa: E402


def replay(name, original):
    x = np.ascontiguousarray(original, dtype=np.float32)
    n = x.shape[1]
    reference = cpu(x)
    np.testing.assert_array_equal(reference.T, reference)
    np.testing.assert_array_equal(np.diag(reference), np.ones(n))

    # Independent unweighted and weighted paths through the v1 evaluator.
    i, j = np.triu_indices(n, 1)
    template = x[0].astype(float)
    template -= template.mean(0)
    original_bits = _geometry(original.astype(float), template, i, j)[1]
    geom = _geometry(x.astype(float), template, i, j)
    np.testing.assert_array_equal(reference[i, j], geom[1].mean(axis=0))
    occ = _observables(geom, np.full(len(x), 1 / len(x)))["occ"]
    delta = np.max(abs(reference[i, j] - occ), initial=0.0)
    assert delta <= 1e-12

    # CPU stress test of the narrow-band repair, not a device timing.
    d = x[:, :, None] - x[:, None, :]
    d2 = np.sum(d * d, axis=-1)
    counts = (d2 < np.float32(0.64)).sum(axis=0, dtype=np.uint32)
    raw_mismatch = np.count_nonzero(counts[i, j] != geom[1].sum(axis=0))
    counts[(np.abs(d2 - np.float32(0.64)) <= 2e-6).any(axis=0)] |= _FLAG
    repaired = _repair(x, counts)
    np.testing.assert_array_equal(counts / len(x), reference)
    return {
        "input": name,
        "frames": len(x),
        "ca": n,
        "pair_frames": len(i) * len(x),
        "changed_by_float32_input": int(np.count_nonzero(original_bits != geom[1])),
        "raw_mismatched_pairs": int(raw_mismatch),
        "rechecked_pairs": repaired,
        "max_error_after_repair": 0,
        "v1_weight_error_within_1e_12": int(delta <= 1e-12),
    }


def verify():
    rows = [json.loads(line) for line in (RESULTS / "stats.jsonl").read_text().splitlines()]
    assert len(rows) == 7 and rows[0]["device"] == "Apple M2 Pro" and rows[0]["setup_s"] > 0
    summary = []
    for slot, ((case, x), row) in enumerate(zip(cases(), rows[1:], strict=True)):
        assert row["device"] == rows[0]["device"] and row["case"] == case
        assert row["max_abs"] == 0 and row["wall_s"] > 0
        assert row["frames"] == len(x) and row["nca"] == x.shape[1]
        assert row["input_bytes"] == x.nbytes and row["output_bytes"] == x.shape[1] ** 2 * 4
        if case.startswith("cutoff"):
            assert row["rechecked_pairs"] >= 3 and cpu(x)[0, 1] == 1 / 3
        summary.append(replay(f"{slot}_{case}", x))
    with np.load(V1 / "results/2026-12-29/E1/reference.npz") as ref:
        for key in sorted(k for k in ref.files if k.endswith("_refs")):
            for index, frames in enumerate(ref[key]):
                summary.append(replay(f"{key}_{index}", frames))
    assert len(summary) == 18
    for invalid in [np.zeros((0, 3, 3)), np.zeros((1, 5, 2)), np.full((1, 4, 3), np.nan)]:
        try:
            cpu(invalid)
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")
    stream = io.StringIO(newline="")
    out = csv.DictWriter(stream, fieldnames=list(summary[0]), lineterminator="\n")
    out.writeheader()
    out.writerows(summary)
    return stream.getvalue()


if __name__ == "__main__":
    report = verify()
    if sys.argv[1:] == ["--print"]:
        print(report, end="")
    else:
        assert report == (RESULTS / "offline.csv").read_text()
        print("T01 OK: six device records, six CPU stress tests and 12 v1 CPU replays")
