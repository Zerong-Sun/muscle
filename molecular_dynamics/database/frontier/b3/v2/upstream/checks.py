"""Regression tests for lineage, endpoint, and atom checks. No hidden structures."""

import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from replay import (
    atom_rms,
    common_group,
    compression,
    entered_from_outside,
    hash_file,
    independent,
    orientation,
    verify_map,
)


class AuditTests(unittest.TestCase):
    def setUp(self):
        self.a = np.random.default_rng(20261229).normal(size=(18, 3))

    def test_new_seed_alone_does_not_make_a_new_origin(self):
        a = self.a
        one = dict(seed=1, stream=11, placed_hash="1", raw_hash="2", raw=a, placed=a)
        other = dict(seed=2, stream=12, placed_hash="3", raw_hash="4", raw=1.3 * a, placed=1.3 * a)
        self.assertTrue(independent(one, other))
        for k in ("seed", "stream", "placed_hash", "raw_hash"):
            self.assertFalse(independent(one, {**other, k: one[k]}))
        self.assertFalse(independent(one, {**other, "placed": a[:, (1, 2, 0)] + 2}))
        self.assertTrue(entered_from_outside(other, a))
        for k in ("placed", "raw"):
            self.assertFalse(entered_from_outside({**other, k: 1.001 * a}, a))

    def test_inner_loss_is_not_continuous(self):
        a = self.a.copy()
        a[4:6] = a[:2] + np.array([0.75, 0, 0])
        b = a.copy()
        b[4:6, 0] += 0.11
        g = SimpleNamespace(a=a, core=np.array([[0, 1], [4, 5]]), d0=np.array([0.75, 0.75]))
        sequence = np.stack([b, a, b, b, b])
        self.assertTrue(common_group(g, sequence[-3:])[1])
        self.assertFalse(common_group(g, sequence)[1])

    def test_chirality_and_atom_distances(self):
        sites = np.array([[0, 1, 2, 3]])
        transformed = self.a[:, (1, 2, 0)] + 1
        self.assertTrue((orientation(self.a, sites) * orientation(transformed, sites) > 0).all())
        self.assertTrue((orientation(self.a, sites) * orientation(-self.a, sites) < 0).all())
        ca, heavy = np.arange(14), np.arange(18)
        first, second = atom_rms(transformed, self.a, ca, heavy)
        self.assertLess(max(first, second), 1e-10)
        transformed[17, 0] += 0.1
        first, second = atom_rms(transformed, self.a, ca, heavy)
        self.assertLess(first, 1e-10)
        self.assertGreater(second, 0.01)
        source = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
        np.testing.assert_allclose(
            compression(source, [source, 0.1 * source], np.arange(2)), [0, 0.14]
        )

    def test_unlocked_sources_fail(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / "data"
            f.write_text("original")
            index = f.with_name("index")
            index.write_text(json.dumps({"data": hash_file(f)}))
            verify_map(index, {"data"})
            with self.assertRaises(ValueError):
                verify_map(index, {"missing"})
            f.write_text("changed")
            with self.assertRaises(ValueError):
                verify_map(index, {"data"})


if __name__ == "__main__":
    unittest.main()
