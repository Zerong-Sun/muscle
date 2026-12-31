"""Offline numerical replay of V22. No OpenMM or MD outputs are imported."""

import csv
import tempfile
import unittest
from pathlib import Path

import generate22 as gen
import numpy as np
import report22
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

HERE = gen.HERE
OUT = gen.OUT


class GenerationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.chain = gen.alg.Joint()

    def test_sources_and_training(self):
        for file in ("protocol.sha256", "energy.sha256", "ablation.sha256"):
            for line in (HERE / file).read_text().splitlines():
                expected, name = line.split()
                self.assertEqual(gen.digest(HERE / name), expected)
        fitted = gen.development()
        saved = gen.read(OUT / "development.json")
        self.assertEqual(fitted["development_sha"], saved["development_sha"])
        self.assertEqual(fitted["replicas"], [0, 1])
        for a, b in zip(fitted["edges"], saved["edges"], strict=True):
            for key in a:
                np.testing.assert_allclose(a[key], b[key], rtol=1e-10, atol=1e-10)

    def test_covalent_exclusions_and_caps(self):
        chain = self.chain
        ij = chain.base.bonds
        graph = csr_matrix((np.ones(len(ij)), ij.T), shape=(797, 797))
        distances = shortest_path(graph, directed=False, unweighted=True)
        np.testing.assert_array_equal(chain.non14, distances >= 4)
        np.testing.assert_array_equal(chain.base.allow, distances >= 3)
        self.assertEqual(chain.n, 233)
        self.assertEqual((chain.kind == "terminal").sum(), 49)
        self.assertEqual((chain.kind == "chi").sum(), 73)
        self.assertTrue({(4, 0), (791, 793)} <= set(map(tuple, chain.pairs)))
        for pair, mask in zip(chain.pairs, chain.masks, strict=True):
            i, j = pair
            self.assertTrue(mask[j] and not mask[i])
            cross = ij[np.logical_xor(mask[ij[:, 0]], mask[ij[:, 1]])]
            self.assertEqual(len(cross), 1)
            self.assertEqual(set(cross[0]), set(pair))

    def test_chain_and_direct_rotations_agree(self):
        c = self.chain
        a = c.prior(0)
        y = c.x.copy()
        for k in np.argsort(-c.masks.sum(1)):
            i, j = c.pairs[k]
            u = y[j] - y[i]
            rotation = gen.alg.Rotation.from_rotvec(u * a[k] / np.linalg.norm(u))
            y[c.masks[k]] = rotation.apply(y[c.masks[k]] - y[i]) + y[i]
        np.testing.assert_allclose(y, c.map(a), rtol=0, atol=2e-13)
        np.testing.assert_allclose(
            c.base.mapping(a[:111]), c.map(np.r_[a[:111], np.zeros(122)]), atol=1e-13
        )

    def test_all_axes_adjoint(self):
        c = self.chain
        theta = c.prior(1) * 0.3
        rng = np.random.default_rng(1222)
        g = rng.normal(size=c.x.shape)
        h = 1.0e-6
        derivatives = np.array(
            [np.sum(g * (c.map(theta + r) - c.map(theta - r))) / (2 * h) for r in np.eye(c.n) * h]
        )
        np.testing.assert_allclose(derivatives, c.adjoint(c.map(theta), g), rtol=1e-6, atol=3e-7)

    def test_full_loss_directional_derivative(self):
        c = self.chain
        initial = np.load(OUT / "paths.npz")["angles"][3]
        direction = c.prior(2)
        prior = c.prior(0)
        h = 1.0e-6
        actual = (
            c.loss(initial + h * direction, 1.1, prior)[0]
            - c.loss(initial - h * direction, 1.1, prior)[0]
        ) / (2 * h)
        expected = c.loss(initial, 1.1, prior)[1] @ direction
        np.testing.assert_allclose(actual, expected, rtol=1.0e-5, atol=1.0e-5)

    def test_all_paths_and_screens(self):
        c = self.chain
        for prefix in ("", "locked_", "control_", "ablation/locked_"):
            meta = gen.read(OUT / (prefix + "geometry.json"))
            file = OUT / (prefix + "paths.npz")
            self.assertEqual(meta["sha256"], gen.digest(file))
            with np.load(file) as data:
                self.assertEqual(data["paths"].shape, (16, 5, 797, 3))
                np.testing.assert_array_equal(data["axes"], c.pairs)
                np.testing.assert_array_equal(data["kinds"], c.kind)
                np.testing.assert_allclose(
                    data["priors"], np.stack([c.prior(i) for i in range(4)]), atol=1e-14
                )
                theta = data["angles"]
                self.assertTrue((abs(theta) <= c.bound + 1e-12).all())
                if prefix:
                    self.assertFalse(theta[:, 111:].any())
                else:
                    self.assertTrue((abs(theta[:, 111:]).max(0) > 1e-8).all())
                for angle, path, record in zip(
                    theta, data["paths"], meta["candidates"], strict=True
                ):
                    for time, x, check in zip(
                        np.linspace(0.0, 1.0, 5), path, record["nodes"], strict=True
                    ):
                        np.testing.assert_allclose(c.map(time * angle), x, rtol=0, atol=1.0e-12)
                        rebuilt = c.check(x)
                        for k in rebuilt:
                            if isinstance(rebuilt[k], float):
                                self.assertAlmostEqual(rebuilt[k], check[k], places=11)
                            else:
                                self.assertEqual(rebuilt[k], check[k])
                    self.assertEqual(record["valid"], all(k["ok"] for k in record["nodes"]))

    def test_pool_contract_and_no_correction(self):
        receipt = gen.read(OUT / "pool.json")
        self.assertEqual(receipt["sha256"], gen.digest(OUT / "pool.npz"))
        self.assertEqual(receipt["correction_s"], 0)
        expected = sum(
            receipt[k] for k in ("prepare_s", "generation_s", "screen_s", "archive_other_s")
        )
        self.assertAlmostEqual(expected, receipt["total_s"])
        with np.load(OUT / "pool.npz") as pool, np.load(OUT / "paths.npz") as archive:
            np.testing.assert_array_equal(pool["ids"], 4 * pool["source"] + pool["strength"])
            np.testing.assert_array_equal(pool["ids"], np.arange(16))
            np.testing.assert_array_equal(pool["starts"], archive["paths"][:, -1])
            np.testing.assert_array_equal(pool["ca"], self.chain.ca)
            self.assertEqual(receipt["selected"], np.flatnonzero(pool["valid"]).tolist())

    def test_diagnostic_chart(self):
        from xml.etree.ElementTree import fromstring

        import chart22

        svg = (HERE / "energy.svg").read_text()
        self.assertEqual(svg, chart22.render())
        self.assertEqual(len(fromstring(svg).findall(".//{*}circle")), 64)

    def test_grouped_interval(self):
        x = np.repeat(np.arange(4), 4)
        result = report22.paired(x)
        self.assertEqual(result["paired_median"], 1.5)
        self.assertEqual(result["resampled_lo"], 0)
        self.assertEqual(result["resampled_hi"], 3)

    def test_physical_ledger_and_statistics(self):
        decision = gen.read(OUT / "analysis/accounting.json")
        self.assertIsNone(decision["speed"])
        self.assertEqual(decision["program"], gen.digest(HERE / "report22.py"))
        self.assertEqual(gen.read(OUT / "physical.json")["propagation_steps"], 0)
        with tempfile.TemporaryDirectory(dir=HERE) as scratch:
            folder = Path(scratch) / "replay"
            report22.make_report(OUT, folder)
            for name, sha in decision["files"].items():
                self.assertEqual(sha, gen.digest(OUT / "analysis" / name))
                with (OUT / "analysis" / name).open() as x, (folder / name).open() as y:
                    for a, b in zip(csv.reader(x), csv.reader(y), strict=True):
                        for u, v in zip(a, b, strict=True):
                            if u != v:
                                np.testing.assert_allclose(float(u), float(v), atol=1e-8, rtol=1e-7)


if __name__ == "__main__":
    unittest.main()
