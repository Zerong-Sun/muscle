"""Check sealed artifacts and resample every stored run using only local inputs."""
import argparse
import csv
import json
import math

import study as s
import numpy as np
import pyarrow.parquet as pq


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def compare(saved, computed):
    assert set(saved) == set(computed)
    for k, v in computed.items():
        if k in {"wall_s", "cpu_s", "y_sha", "sample_sha"}:
            continue
        if isinstance(v, (float, np.floating)):
            assert math.isclose(float(saved[k]), v, abs_tol=3e-12, rel_tol=3e-12), (k, saved[k], v)
        else:
            assert saved[k] == str(v), (k, saved[k], v)


def main(strict):
    out = s.HERE/"results"
    for key, loc, file in [("outputs", out, "manifest.json"), ("inputs", s.HERE, "plan.json")]:
        checksums = json.loads((out/file).read_text())[key]
        for name, digest in checksums.items():
            if s.file_sha(loc/name) != digest:
                raise ValueError("frozen artifact changed: " + name)
    theory = s.analytic()
    for r, v in zip(read(out/"theory.csv"), theory.values(), strict=True):
        compare(r, v)
    samples = pq.read_table(out/"weights.parquet", use_threads=False, pre_buffer=False)
    stream, summary, metrics = (iter(read(out/(k+".csv"))) for k in ["runs", "summary", "metrics"])
    exact, p = 0, 0
    for d in s.DIMS:
        for method in s.METHODS:
            for n in s.SIZES:
                rows = []
                for rep in range(s.REPS):
                    recorded = next(stream)
                    generated, arrays = s.simulate(method, d, n, rep)
                    compare(recorded, generated)
                    rows.append(generated)
                    exact += int(all(generated[key] == recorded[key] for key in ["sample_sha", "y_sha"]))
                    if n == max(s.SIZES) and rep == 0:
                        part = samples.slice(p, n)
                        assert set(part["d"].to_pylist()) == {d}
                        assert set(part["method"].to_pylist()) == {method}
                        assert set(part["rep"].to_pylist()) == {0}
                        np.testing.assert_array_equal(part["sample"].to_numpy(), np.arange(n))
                        archived = [part[key].to_numpy() for key in ("z", "residual", "weight")]
                        assert s.signature(*archived) == recorded["sample_sha"]
                        np.testing.assert_allclose(archived, arrays, rtol=3e-12, atol=3e-12)
                        p += n
                gate, stats = s.evaluate(d, method, n, rows, theory[d, method])
                compare(next(summary), gate)
                for metric in stats:
                    compare(next(metrics), metric)
    assert p == samples.num_rows == 122880
    assert all(next(it, None) is None for it in (stream, summary, metrics))
    if strict:
        assert exact == 1440
    print(f"All 1440 runs, 225 metrics and 45 gates verified. Byte-identical streams: {exact}/1440.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--strict", action="store_true")
    main(parser.parse_args().strict)
