"""CPU-only replay and independent checks of the fixed V19 endpoint audit."""

import csv
import hashlib
import json
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest
from scipy.spatial.distance import pdist
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
V18 = HERE.parent / "v18/results"
OUT = HERE / "results"
RT = 0.00831446261815324 * 320


def isolated():
    with patch.dict(sys.modules), patch.object(sys, "path", sys.path.copy()):
        sys.path.insert(0, str(HERE))
        for key in ("transport19", "diagnose19", "backbone18"):
            sys.modules.pop(key, None)
        import diagnose19
        import transport19

        return transport19, diagnose19


m, diagnostics = isolated()


def read(name):
    with (OUT / name).open() as f:
        return list(csv.DictReader(f))


@pytest.fixture(scope="module")
def bundle():
    with np.load(OUT / "data.npz") as archive:
        return dict(archive)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def test_frozen_sources_and_v18_selection(bundle):
    for line in (HERE / "protocol.sha256").read_text().splitlines():
        expected, name = line.split()
        assert digest(HERE / name) == expected
    hashes = {
        "diagnose19.py": ("8f27f82682f6dccc08eff16755b5bd42" "b4597bf902bc1ccc8ef6643bf78f7371"),
        "../v18/backbone18.py": (
            "8bd3e6f0aaf24c4404515cef4e459fbe" "dafe81a384022655b7bf8b5123084668"
        ),
        "../v18/physical18.py": (
            "ce90f0d38c34d4652040b2370c462e91" "441a916250b8b154680d0bf2224d7353"
        ),
        "../v11/results/1gcyA02/edges.json": (
            "a49bf70a3b0859823f20d69fd767234f" "22cd3c5b96b306b46d32fae9f0590369"
        ),
        "../../internal/data/1gcyA02.pdb": (
            "1a367797c91ec58e90e369c893f43600" "acffa0ed4eb82de02485b81ac2cd8f2a"
        ),
        "../../internal/data/1gcyA02.bonds": (
            "fab70eba021291459384d9f9d168a984" "d747e0f110d53c86b825e34001a0bba0"
        ),
        "../../b2/v1/inputs/1gcyA02.npz": (
            "e2448386a4bab4cc1f9b682754f0678e" "f8ad635789922a7c3fe842066f3fd899"
        ),
        "results/contact_audit.csv": (
            "7fd40e79c6085cbf64b5e4153f10e264" "436585d2a6a76b265ba4ed79486ce955"
        ),
        "results/costs.json": (
            "5d832eef5420c2280874180bcede6acb" "60f698f4148834eac8630b91d864f07b"
        ),
        "results/data.npz": ("4946325f0516f6b3ac6a3454d22cc3fe" "57f18a4f9c683acc58cd2dba55cfcb3d"),
        "results/frames.csv": (
            "eda4b6546412e4319cea5d2aafa3a89a" "da501c06eccb0753f2ff95bb1e3ca3a9"
        ),
        "results/proposals.csv": (
            "c6a1fbf58bd9c3ae9c510d126fecf783" "1d5a9d7363fa549718604176ebfa0676"
        ),
    }
    for name, sha in hashes.items():
        assert digest(HERE / name) == sha
    meta = json.loads((OUT / "costs.json").read_text())
    for name, sha in meta["inputs"].items():
        assert digest(V18 / name) == sha
    assert meta["total_s"] >= meta["energies_s"] + meta["setup_s"] > 0
    records = json.loads((V18 / "screen.json").read_text())["records"]
    ids = [r["id"] for r in records if r["ok"] and r["min_nm"] >= 0.83]
    assert ids == bundle["channels"].tolist() == [1, 2, 5, 6, 9, 10, 13, 14]
    with np.load(V18 / "corrected.npz") as c:
        starts = dict(zip(c["ids"], c["starts"], strict=True))
        np.testing.assert_array_equal(bundle["anchors"][1:], [starts[i] for i in ids])
    with np.load(V18 / "direct.npz") as d, np.load(V18 / "deep.npz") as v:
        ref = d["paths"][:, 0]
        np.testing.assert_array_equal(ref, np.broadcast_to(ref[0], ref.shape))
        gap = np.max(abs(ref[0] - bundle["anchors"][0, bundle["ca"]]))
        assert gap == meta["independent_A_max_ca_gap_nm"]
        np.testing.assert_array_equal(
            bundle["inputs"], np.concatenate((d["ends"], v["ends"], bundle["anchors"]))
        )
    for k, shape in {
        "inputs": (41, 797, 3),
        "anchors": (9, 797, 3),
        "before": (41,),
        "energies": (41, 2, 8, 2),
        "after": (41, 797, 3),
        "owner": (797,),
        "bonds": (392, 2),
        "ca": (56,),
    }.items():
        assert bundle[k].shape == shape and np.isfinite(bundle[k]).all()


def compare(name, rows, n):
    stored = read(name)
    assert len(stored) == len(rows) == n
    for original, replayed in zip(stored, rows, strict=True):
        assert list(original) == list(replayed)
        for k, value in replayed.items():
            if isinstance(value, float | np.floating):
                assert np.isfinite(value)
                assert float(original[k]) == pytest.approx(value, abs=1e-13, rel=1e-13), k
            else:
                assert original[k] == str(value), k


def test_all_archived_tables_and_after_coordinates(bundle):
    rows, frames, after = m.evaluate(bundle, bundle["before"], bundle["energies"])
    compare("proposals.csv", rows, 1312)
    compare("frames.csv", frames, 82)
    compare("contact_audit.csv", diagnostics.report(), 106)
    np.testing.assert_allclose(after, bundle["after"], atol=1.0e-13, rtol=0)


@pytest.fixture(scope="module")
def maps(bundle):
    a = bundle["anchors"]
    return m.maps(a[0], a[1:], bundle["owner"])


def test_group_ownership_rotations_and_template_mapping(bundle, maps):
    chain = diagnostics.Chain()
    rot, disp = maps
    owner, a = bundle["owner"], bundle["anchors"]
    np.testing.assert_array_equal(chain.ca, bundle["ca"])
    np.testing.assert_array_equal(np.flatnonzero(owner == np.arange(797)), chain.hid)
    h_bonds = chain.bonds[~chain.heavy[chain.bonds].all(1)]
    assert {tuple(sorted(ij)) for ij in h_bonds} == {tuple(sorted(ij)) for ij in bundle["bonds"]}
    i, j = bundle["bonds"].T
    np.testing.assert_array_equal(owner[i], owner[j])
    np.testing.assert_array_equal(owner[owner], owner)
    np.testing.assert_array_equal(rot, rot[:, :, owner])
    np.testing.assert_array_equal(disp, disp[:, owner])
    np.testing.assert_allclose(np.linalg.det(rot), 1.0, atol=1e-12, rtol=0)
    assert np.max(abs(rot @ rot.swapaxes(-1, -2) - np.eye(3))) < 1e-12
    mapped = np.stack([m.transform(a[0], owner, rot[1, k], disp[k], 1.0, 1) for k in range(8)])
    np.testing.assert_allclose(mapped[:, chain.hid], a[1:, chain.hid], atol=1e-12, rtol=0)
    # Matching heavy atoms is insufficient to reproduce the hydrogen geometry.
    assert np.max(abs(mapped - a[1:])) == pytest.approx(0.07325343180897981)


def q_ref(x, ca, a):
    """Independent scale, template and direction selector."""
    sources = np.column_stack((np.zeros(8, int), np.arange(1, 9))).ravel()
    d2 = np.sum(np.square(a[:, ca] - x[ca]), axis=(1, 2)) / len(ca)
    score = -d2[sources] / (2 * 0.12**2)
    p = 0.10 / 16 + 0.90 * np.exp(score - logsumexp(score))
    return np.tile(p * 0.5, 2)


def state(x, ca):
    d = np.linalg.norm(x[ca[[24, 25, 27]]] - x[ca[50]], axis=1)
    return 1 if min(d) >= 0.83 else -1 if max(d) < 0.77 else 0


def lengths(x, ij):
    return np.linalg.norm(x[ij[:, 0]] - x[ij[:, 1]], axis=1)


def test_all_edges_probabilities_inverse_and_rejection(bundle, maps):
    rows = read("proposals.csv")
    frames = read("frames.csv")
    rot, disp = maps
    ca, owner, anchors, bonds = [bundle[k] for k in ("ca", "owner", "anchors", "bonds")]
    rng = np.random.default_rng(2026123119)
    accepted = []
    attempted_cross = 0
    for t, x in enumerate(bundle["inputs"]):
        q = q_ref(x, ca, anchors)
        assert q.min() >= 0.1 / 32 and q.sum() == pytest.approx(1.0)
        selected = int(np.searchsorted(q.cumsum(), rng.random()))
        u = rng.random()
        e = bundle["before"][t]
        origin = state(x, ca)
        for si, scale in enumerate((0.01, 1.0)):
            crossing = []
            masses = []
            for code in range(16):
                k, d = divmod(code, 2)
                sign = 1 - 2 * d
                pos = 16 * si + code
                r = rows[t * 32 + pos]
                assert (
                    int(r["frame"]),
                    float(r["scale"]),
                    int(r["channel"]),
                    int(r["direction"]),
                ) == (t, scale, k, sign)
                y = m.transform(x, owner, rot[si, k], disp[k], scale, sign)
                back = m.transform(y, owner, rot[si, k], disp[k], scale, -sign)
                target = state(y, ca)
                assert (origin, target) == (int(r["source"]), int(r["target"]))
                assert np.max(abs(x - back)) < 1.0e-9
                assert np.max(abs(lengths(y, bonds) - lengths(x, bonds))) < 1.0e-9
                forward = q[pos]
                reverse = q_ref(y, ca, anchors)[pos ^ 1]
                f = bundle["energies"][t, si, k, d]
                log_ratio = (e - f) / RT + np.log(reverse / forward)
                alpha, beta = min(0.0, log_ratio), min(0.0, -log_ratio)
                lhs = -e / RT + np.log(forward) + alpha
                rhs = -f / RT + np.log(reverse) + beta
                assert abs(lhs - rhs) / max(1, abs(lhs), abs(rhs)) < 1e-10
                for name, value in [
                    ("forward", forward),
                    ("reverse", reverse),
                    ("energy_kj_mol", e),
                    ("delta_kj_mol", f - e),
                    ("log_accept", alpha),
                    ("log_reverse_accept", beta),
                ]:
                    assert float(r[name]) == pytest.approx(value, rel=1e-13, abs=1e-12)
                masses.append(np.log(2 * forward) + alpha)
                if origin * target == -1:
                    crossing.append(code)
                assert int(r["pick"]) == (pos == selected)
                if selected == pos:
                    ok = np.log(u) < alpha
                    assert float(r["u"]) == u and int(r["accept"]) == ok
                    if t < 32 and target * origin == -1:
                        attempted_cross += 1
                    if ok:
                        accepted.append((t, scale, origin, target))
                        np.testing.assert_allclose(bundle["after"][t], y, atol=1e-13, rtol=0)
                    else:
                        np.testing.assert_array_equal(bundle["after"][t], x)
                else:
                    assert r["u"] == "" and int(r["accept"]) == 0
            frame = frames[2 * t + si]
            geometric = 2 * sum(q[16 * si + c] for c in crossing)
            assert float(frame["p_geometric"]) == pytest.approx(geometric)
            assert float(frame["p_accept"]) == pytest.approx(
                np.exp(logsumexp(masses)), rel=1e-12, abs=0.0
            )
            if crossing:
                expected = logsumexp([masses[c] for c in crossing]) / np.log(10)
                assert float(frame["log10_cross"]) == pytest.approx(expected, rel=1e-13)
            else:
                assert frame["log10_cross"] == ""
    assert attempted_cross == 1 and accepted == [(13, 0.01, 0, 0)]


def test_geometry_on_crossing_edges(bundle, maps):
    chain = diagnostics.Chain()
    rot, disp = maps
    heavy = chain.hid
    i, j = np.triu_indices(len(heavy), 1)
    mask = chain.allow[heavy[i], heavy[j]]

    def check_geometry(x):
        h = lengths(x, chain.heavybonds)
        outside = int(np.sum((h < 0.095) | (h > 0.19)))
        near = pdist(x[heavy])[mask]
        return h, outside, int(np.sum(near <= 0.18)), float(near.min())

    for x in bundle["inputs"][:32]:
        _, bad, clashes, _ = check_geometry(x)
        assert bad == clashes == 0
    records = read("contact_audit.csv")
    selected = [r for r in records if int(r["frame"]) < 32]
    assert len(records) == 106 and len(selected) == 59
    assert len({r["frame"] for r in selected}) == 8
    for r in records:
        t, k, s = map(int, (r["frame"], r["channel"], r["sign"]))
        x = bundle["inputs"][t]
        y = m.transform(x, bundle["owner"], rot[1, k], disp[k], 1.0, s)
        assert state(x, chain.ca) * state(y, chain.ca) == -1
        h, bad, clashes, d = check_geometry(y)
        assert bad == int(r["heavy_outside"]) and clashes == int(r["clashes"])
        assert (
            float(r["min_heavy_nm"]) == pytest.approx(d) if d <= 0.24 else r["min_heavy_nm"] == ""
        )
        change = np.max(abs(h - lengths(x, chain.heavybonds)))
        assert float(r["max_heavy_change_nm"]) == pytest.approx(change)
        if t < 32:
            assert bad > 0 and r["ok"] == "False"
    assert sum(int(r["clashes"]) > 0 for r in selected) == 42
    assert max(float(r["log_accept"]) for r in selected) == pytest.approx(-4458.333451213017)
    assert min(float(r["delta_kj_mol"]) for r in selected) == pytest.approx(11865.811940740394)


def test_invalid_direction_and_nonfinite_energy_fail_closed(bundle, maps):
    with pytest.raises(ValueError):
        m.transform(bundle["inputs"][0], bundle["owner"], maps[0][0, 0], maps[1][0], 1.0, 0)
    for values in [
        (np.inf, 1, 0.1, 0.1),
        (0, np.nan, 0.1, 0.1),
        (0, 1, -1, 0.1),
        (0, 1, 0.5, 0),
        (0, 1, 0.1, 1.1),
    ]:
        with pytest.raises(ValueError):
            m.ratio(*values)
