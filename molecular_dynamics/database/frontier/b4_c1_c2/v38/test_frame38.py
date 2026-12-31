import frame38 as m
import numpy as np
import score37 as a  # noqa: E402

ROOT = m.HERE / "results"


def local(d):
    with (
        np.load(ROOT / d / "shots.npz") as z,
        np.load(m.HERE.parent / "v33/results" / d / "bank.npz") as bank,
    ):
        return m.Local(z["anchors"], z["p"], z["h"], z["mass"], bank["bonds"])


def test_rotation_and_optimality():
    for row in (m.HERE / "protocol.sha256").read_text().splitlines():
        sha, file = row.split("  ")
        assert m.tr.f.sha(m.HERE / file) == sha
    for d in a.DOMAINS:
        op = local(d)
        np.testing.assert_allclose(op.q @ op.q.T, np.eye(len(op.q)), atol=5.0e-12)
        np.testing.assert_allclose(np.linalg.det(op.rot), 1.0, atol=1.0e-12)
        assert op.sigma.min() > 0
        with np.load(m.HERE.parent / "v33/results" / d / "bank.npz") as z:
            edges, near = m.graph_edges(op.heavy, z["bonds"])
        for j in (1, -1):
            x, y = op.anchors[::j]
            np.testing.assert_allclose(op.apply(x, j), y, rtol=0, atol=1.0e-9)
        # Check the polar optimum using explicit derivatives in independent coordinates.
        from scipy.sparse import coo_matrix

        deriv = []
        for x in op.anchors:
            i, j, w = np.array(edges).T
            i, j = np.searchsorted(op.heavy, [i, j])
            y = x[op.heavy]
            u = m.tr.unit(y[i] - y[j]) * w[:, None]
            data = np.column_stack([u / op.scale[i], -u / op.scale[j]])
            idx = np.column_stack([3 * k[:, None] + np.arange(3) for k in (i, j)])
            deriv.append(
                coo_matrix(
                    (data.ravel(), (np.repeat(np.arange(len(i)), 6), idx.ravel())),
                    shape=(len(i), len(op.q)),
                ).tocsr()
            )
        val = ((deriv[1] @ op.q - deriv[0].toarray()) ** 2).sum() + 0.005 * (
            (op.q - np.eye(len(op.q))) ** 2
        ).sum()
        expected = sum(x.multiply(x).sum() for x in deriv) + 0.01 * len(op.q) - 2 * op.sigma.sum()
        np.testing.assert_allclose(val, expected, atol=1.0e-8, rtol=1.0e-10)


def test_replay_and_reverse():
    for d in a.DOMAINS:
        op = local(d)
        with (
            np.load(ROOT / d / "shots.npz") as z,
            np.load(m.HERE.parent / "v37/results" / d / "shots.npz") as ref,
        ):
            np.testing.assert_array_equal(z["x"], ref["x"])
            for x, y, s in zip(z["x"], z["y"], a.rows(ROOT / d / "shots.csv"), strict=True):
                sign = int(s["s"])
                if not sign:
                    np.testing.assert_array_equal(x, y)
                    continue
                np.testing.assert_allclose(op.apply(x, sign), y, rtol=0, atol=1.0e-9)
                np.testing.assert_allclose(op.apply(y, -sign), x, rtol=0, atol=1.0e-9)


def test_score(tmp_path):
    a.run(ROOT, tmp_path / "output")
    for f in (m.HERE / "analysis").glob("*.csv"):
        left, right = a.rows(f), a.rows(tmp_path / "output" / f.name)
        for q, r in zip(left, right, strict=True):
            for k, v in q.items():
                if v != r[k]:
                    np.testing.assert_allclose(float(v), float(r[k]), atol=1e-9)
    data = a.rows(m.HERE / "analysis/summary.csv")
    assert [int(r["accepted"]) for r in data] == [35, 26, 3, 0, 0]
