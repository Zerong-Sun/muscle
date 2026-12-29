"""Compare newly recomputed D1 outputs across platforms. Originals stay byte-exact."""

import csv
import hashlib
import json
import math

import numpy as np


def _close(a, b):
    # Different vector math and reduction orders can change the final mantissa bits.
    return (
        math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, abs_tol=1e-12, rel_tol=1e-12)
    )


def compare_prediction(expected, actual, path="prediction"):
    """Keep discrete predictions, missing values, keys and list order exact."""
    if isinstance(expected, dict):
        assert isinstance(actual, dict) and expected.keys() == actual.keys(), path
        for key, value in expected.items():
            compare_prediction(value, actual[key], f"{path}.{key}")
    elif isinstance(expected, list):
        assert isinstance(actual, list) and len(expected) == len(actual), path
        for i, value in enumerate(expected):
            compare_prediction(value, actual[i], f"{path}[{i}]")
    elif isinstance(expected, float) and not path.endswith(".condition"):
        assert isinstance(actual, (float, np.floating)) and _close(expected, actual), (
            path,
            expected,
            actual,
        )
    else:
        assert type(expected) is type(actual) and expected == actual, (path, expected, actual)


def _compare_csv(reference, replay, continuous):
    with reference.open(newline="") as a, replay.open(newline="") as b:
        before, after = csv.reader(a), csv.reader(b)
        header = next(before)
        assert header == next(after), reference
        assert set(continuous) <= set(header), (reference, continuous)
        for i, (left, right) in enumerate(zip(before, after, strict=True), start=2):
            for col, x, y in zip(header, left, right, strict=True):
                if x == y:
                    continue
                at = (reference.name, i, col, x, y)
                assert col in continuous and x and y, at
                assert _close(float(x), float(y)), at


def compare_outputs(archive, replay, hashes, columns, *, manifests=()):
    """Check every digest before allowing roundoff in the second computation."""
    for root in (archive, replay):
        assert {p.name for p in root.iterdir()} - set(manifests) == set(hashes), root
    for name, digest in hashes.items():
        reference, actual = archive / name, replay / name
        assert hashlib.sha256(reference.read_bytes()).hexdigest() == digest, reference
        if hashlib.sha256(actual.read_bytes()).hexdigest() == digest:
            continue
        if name in columns:
            _compare_csv(reference, actual, columns[name])
        elif name == "truth.json":
            compare_prediction(json.loads(reference.read_text()), json.loads(actual.read_text()))
        elif name == "events.npz":
            # Compression varies with zlib. All event data are discrete.
            with (
                np.load(reference, allow_pickle=False) as a,
                np.load(actual, allow_pickle=False) as b,
            ):
                assert a.files == b.files
                for key in a.files:
                    np.testing.assert_array_equal(a[key], b[key], strict=True)
        else:
            raise AssertionError(f"Replay mismatch for exact file {name}")
