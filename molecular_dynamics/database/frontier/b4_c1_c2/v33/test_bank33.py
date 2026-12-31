import json

import bank33 as b
import numpy as np
import score33


def test_frozen_inputs_and_energies():
    for row in (b.HERE / "protocol.sha256").read_text().splitlines():
        digest, rel = row.split("  ")
        assert b.f.sha(b.HERE / rel) == digest
    for d in b.f.DOMAINS:
        folder = b.HERE / "results" / d
        report = json.loads((folder / "cost.json").read_text())
        base = b.f.ROOT / "v31/results" / d
        info = json.loads((base / "minimized.json").read_text())
        assert report["system"] == info["system_sha256"]
        _, ca, pairs = b.f.geometry(d)
        with np.load(folder / "bank.npz") as z, np.load(base / "minimized.npz") as raw:
            expected = [a["after_kj_mol"] for a in info["records"]]
            np.testing.assert_allclose(z["energy"][:: b.K], expected, atol=1e-6, rtol=0)
            x = raw["starts"]
            np.testing.assert_array_equal(b.f.label(b.f.distances(x[:, ca], pairs)), z["states"])
            rotor = (*z["axis"], z["moving"])
            assert not set(z["moving"]) & set(ca)
            bonds = z["bonds"]
            for a in x:
                y = b.rotate(a, rotor, 0.75)
                np.testing.assert_allclose(
                    b.f.distances(a, bonds), b.f.distances(y, bonds), atol=1e-12
                )


def test_sequential_replay_and_balance():
    for name in b.f.DOMAINS:
        with np.load(b.HERE / "results" / name / "bank.npz") as z:
            energy = z["energy"]
            assert np.isfinite(energy).all()
            pilot = np.full_like(energy, np.nan)
            pilot[b.PILOT] = energy[b.PILOT]
            logz, q = b.guide(pilot)
            assert q.min() > 0 and abs(q.sum() - 1) < 1e-12
            np.testing.assert_allclose(q, z["q"])
            y, u = b.draws(name, q)
            assert np.union1d(y, b.PILOT).size == b.B * b.K
            for arm, offset in [("direct", 0.0), ("expanded", logz)]:
                target = -energy / b.f.RT - offset
                path, take = b.sample(target, q, y, u)
                np.testing.assert_array_equal(path, z[arm])
                np.testing.assert_array_equal(take, z[arm + "_take"])
                p = b.norm(target)
                flow = p[:, None] * q[None, :]
                h = target - np.log(q)
                flux = flow * np.exp(np.minimum(h[None, :] - h[:, None], 0.0))
                np.testing.assert_allclose(flux, flux.T, rtol=1e-9, atol=1e-14)
                np.testing.assert_allclose(
                    b.norm(target + offset), b.norm(-energy / b.f.RT), atol=1e-11
                )


def test_all_scores():
    report = json.loads((b.HERE / "results/summary.json").read_text())
    for name in b.f.DOMAINS:
        row = score33.analyze(name)
        for key in ("direct", "restored", "expanded"):
            for field, val in row[key].items():
                np.testing.assert_allclose(val, report[name][key][field], rtol=1e-9, atol=1e-11)
        assert row["restored"]["backbone_tv"] < 0.003 and row["external_tv"] > 0.65
        if min(row["states"]) == 0:
            assert row["expanded"]["closed_to_open"] == row["expanded"]["open_to_closed"] == 0
