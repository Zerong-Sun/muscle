import chart39 as c
import numpy as np
import score39 as s

ROOT = c.HERE / "results"


def test_chart_derivatives():
    for manifest in ("protocol.sha256", "energy.sha256"):
        for line in (c.HERE / manifest).read_text().splitlines():
            digest, path = line.split("  ")
            assert c.m.tr.f.sha(c.HERE / path) == digest
    # Fully independent finite-difference log volume for a small non-collinear test.
    rng = np.random.default_rng(39)
    x = rng.normal(size=(6, 3))
    op = c.Chart(
        x,
        np.arange(6),
        rng.uniform(0.8, 1.4, (6, 1)),
        [(i, j, 1.0 / (j - i)) for i in range(6) for j in range(i + 1, 6)],
    )
    u = rng.normal(size=18) * 0.02
    z, ld = op.forward(u)
    rev, ldr, _ = op.inverse(z)
    np.testing.assert_allclose(rev, u, atol=1e-10)
    np.testing.assert_allclose(ld, ldr, atol=1e-9)
    jac = np.array(
        [(op.forward(u + h)[0] - op.forward(u - h)[0]) / 2.0e-5 for h in np.eye(18) * 1e-5]
    )
    np.testing.assert_allclose(ld, np.linalg.slogdet(jac)[1], atol=1e-7)


def test_replay_all_maps():
    for d in s.a.DOMAINS:
        op, x, arr = c.build(d)
        z = np.load(ROOT / d / "proposal.npz")
        meta = s.a.read(ROOT / d / "proposals.json")
        for y, row in zip(z["y"], meta["records"], strict=True):
            i = row["i"]
            assert int(arr[i]["s"]) == row["s"]
            if not row["ok"]:
                np.testing.assert_array_equal(x[i], y)
                continue
            v, forward, _ = op.transform(x[i], row["s"])
            back, reverse, _ = op.transform(y, -row["s"])
            np.testing.assert_allclose(v, y, rtol=0, atol=1e-9)
            np.testing.assert_allclose(back, x[i], rtol=0, atol=1e-9)
            np.testing.assert_allclose([forward, reverse], [row["jac"], -row["jac"]], atol=5e-8)
            np.testing.assert_allclose(
                np.linalg.norm(x[i, op.h] - x[i, op.p], axis=-1),
                np.linalg.norm(y[op.h] - y[op.p], axis=-1),
                atol=1e-12,
            )


def test_support_and_scores():
    rows = sum((s.domain(d, ROOT)[0] for d in s.a.DOMAINS), [])
    assert len(rows) == 96
    assert sum(r["ok"] for r in rows) == 95
    for r in rows:
        assert r["accepted"] <= r["supported"] <= r["ok"]
        if r["ok"]:
            reverse = r["du"] / s.a.RT - r["metric"] + r["rev_jac"]
            assert abs(reverse + r["ratio"]) < 1e-8
    for r, q in zip(s.stats(rows), s.a.rows(ROOT / "summary.csv"), strict=True):
        assert r["domain"] == q["domain"]
        for k, v in r.items():
            if k != "domain":
                np.testing.assert_allclose(v, float(q[k]), atol=1e-9)
