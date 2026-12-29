"""Run with python -B -m stats from e1/v2. Requires the macOS GPU."""

import json
from time import perf_counter

import numpy as np

from . import DeviceStats, cpu


def cases():
    rng = np.random.default_rng(57261)
    for count, width in ((1, 1), (5, 35), (13, 56), (8, 35)):
        yield "random", rng.normal(size=(count, width, 3)).astype(np.float32)
    x = np.zeros((3, 5, 3), dtype=np.float32)
    x[:, 1, 0] = [np.nextafter(np.float32(0.8), np.float32(0)), 0.8, 0.9]
    x[:, 2] = (0.48, 0.64, 0)
    x[:, 3] = (1.0, -0.8, 0.6)
    x[:, 4] = (1.8, -0.8, 0.6)
    yield "cutoff", x
    yield "cutoff_reversed", x[::-1].copy()


if __name__ == "__main__":
    start = perf_counter()
    with DeviceStats() as stats:
        print(json.dumps(dict(device=stats.device, setup_s=perf_counter() - start)), flush=True)
        for name, xyz in cases():
            matrix = stats.compute(xyz)
            oracle = cpu(xyz)
            error = np.abs(matrix - oracle)
            print(json.dumps(dict(case=name, max_abs=float(error.max()), **stats.last)), flush=True)
            np.testing.assert_array_equal(matrix, oracle)
            if name.startswith("cutoff"):
                assert stats.last["rechecked_pairs"] >= 3 and matrix[0, 1] == 1 / 3
