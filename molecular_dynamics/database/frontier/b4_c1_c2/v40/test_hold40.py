
import numpy as np
import score40 as s
import trial40 as t


def check_hashes(folder, file):
    for row in (folder / file).read_text().splitlines():
        digest, path = row.split("  ")
        assert t.tr.f.sha(folder / path) == digest


def verify_domain(root, d, draws):
    meta = s.a.read(root / d / "ledger.json")
    src = s.ROOT / "v37/results" / d
    with (
        np.load(root / d / "trial.npz") as z,
        np.load(src / "shots.npz") as ref,
        np.load(s.ROOT / "v33/results" / d / "bank.npz") as bank,
    ):
        assert meta["digest"] == s.a.read(src / "ledger.json")["system"]
        np.testing.assert_allclose(z["anchors"], ref["anchors"], atol=1.0e-10, rtol=0)
        op = t.m.Local(z["anchors"], ref["p"], ref["h"], ref["mass"], bank["bonds"])
        x, y = z["x"], z["y"]
        assert np.isfinite(z["thermo"]).all() and x.shape == y.shape
        assert len(x) == len(meta["records"]) == 16
        met = s.a.log_metric(y, ref["p"], ref["h"], ref["mass"]) - s.a.log_metric(
            x, ref["p"], ref["h"], ref["mass"]
        )
        ends = z["ends"]
        for i, r in enumerate(meta["records"]):
            seeds, u = draws(d, *divmod(i, 8))
            assert seeds == r["seeds"] and r["u"] == u
            assert r["k"] * 8 + r["j"] == i
            np.testing.assert_allclose(op.apply(x[i], r["s"]), y[i], atol=1.0e-10, rtol=0)
            np.testing.assert_allclose(op.apply(y[i], -r["s"]), x[i], atol=1.0e-10, rtol=0)
            ratio = (r["e0"] - r["e1"]) / s.a.RT + met[i]
            np.testing.assert_allclose(ratio, r["ratio"], atol=1.0e-10)
            assert r["take"] == (r["s"] * r["end"] == -1 and np.log(u) < ratio)
            if not r["take"]:
                # Matched seeds and starts can still differ after CPU reductions.
                np.testing.assert_array_equal(z["paths"][i, 0, 0], z["paths"][i, 1, 0])
                np.testing.assert_allclose(ends[i, 0], ends[i, 1], atol=1e-4, rtol=0)


def test_inputs():
    check_hashes(t.HERE, "protocol.sha256")
    check_hashes(t.HERE, "score.sha256")


def test_fresh_decisions():
    for d in s.a.DOMAINS:
        verify_domain(t.HERE / "results", d, t.draws)


def test_hold_and_cost():
    root = t.HERE / "results"
    records = []
    cost = s.a.read(root / "costs.json")
    for d in s.a.DOMAINS:
        rows, _ = s.evaluate(d, root / d)
        records.extend(rows)
    for r, q in zip(s.summarize(records), s.a.rows(root / "summary.csv"), strict=True):
        assert dict((k, str(v)) for k, v in r.items()) == q
    assert s.costs(cost["domains"]) == cost
    assert sum(r["strict_after_swap"] for r in records) == 4
    assert sum(r["local"] for r in records if not r["arm"]) == 0
