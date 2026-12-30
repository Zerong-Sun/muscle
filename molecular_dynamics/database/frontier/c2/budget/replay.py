"""Regenerate all budget searches and both confirmations, ignoring elapsed clocks."""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "results/2026-12-30/C2-003"


def replay():
    with tempfile.TemporaryDirectory(dir=HERE) as temp:
        out = Path(temp) / "runs"
        subprocess.run(
            [sys.executable, "-B", str(HERE / "campaign.py"), "--out", str(out)], check=True
        )
        if {p.name for p in BASE.iterdir()} != {p.name for p in out.iterdir()}:
            raise ValueError("different confirmation selection")
        inputs = sorted(BASE.glob("*.parquet"))
        for f in inputs:
            ref = pq.read_table(f, use_threads=False)
            actual = pq.read_table(out / f.name, use_threads=False)
            if ref.schema != actual.schema:
                raise ValueError("changed schema")
            for name in ref.column_names:
                x = np.asarray(ref[name].to_pylist())
                y = np.asarray(actual[name].to_pylist())
                if x.dtype.kind == "f":
                    np.testing.assert_allclose(x, y, atol=1e-14, rtol=1e-12, equal_nan=False)
                else:
                    np.testing.assert_array_equal(x, y)
        print("Verified", len(inputs), "budget and confirmation ensembles", flush=True)


if __name__ == "__main__":
    replay()
