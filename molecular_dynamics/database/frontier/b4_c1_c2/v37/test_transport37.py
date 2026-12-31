"""Offline tests for V37 frozen trajectories and the shared scoring interface."""

import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
RAW = HERE / "results"


def isolated():
    names = ("transport37", "field30", "run31", "score31", "score37", "strain37")
    saved = {name: sys.modules.pop(name) for name in names if name in sys.modules}
    try:
        with patch.object(sys, "path", sys.path.copy()):
            sys.path.insert(0, str(HERE))
            import score37
            import strain37
            import transport37

            return score37, strain37, transport37
    finally:
        for name in names:
            sys.modules.pop(name, None)
        sys.modules.update(saved)


s, geometry, tr = isolated()


def test_hashes_selection_and_costs():
    for manifest in ("protocol.sha256", "assessment.sha256"):
        for line in (HERE / manifest).read_text().splitlines():
            sha, path = line.split()
            assert s.digest(HERE / path) == sha
    costs = s.read(HERE / "analysis/costs.json")
    for domain, ids in zip(s.DOMAINS, ([3, 7], [2, 6], [2, 4]), strict=True):
        ledger = costs["domains"][domain]
        _, _, digest, gap, selected, _, _ = tr.inputs(domain)
        assert ids == selected == ledger["ids"]
        assert digest == ledger["system"] and gap == ledger["gap"]
        assert ledger["setup_s"] + ledger["md_s"] + ledger["move_s"] <= ledger["total_s"]
        for name, sha in ledger["source_sha256"].items():
            assert s.digest(RAW / domain / name) == sha
    assert costs["worker_totals_s"]["total_s"] == pytest.approx(26.448263959027827)
    upstream = s.read(s.ROOT / "v31/results/costs.json")["stages"]
    generation = sum(r["deep"]["charged_full_s"] for r in upstream.values())
    v35 = s.read(s.ROOT / "v35/checks/results/assessment.json")["total_s"]
    assert generation + v35 == pytest.approx(198.97936695697717)


@pytest.mark.parametrize("domain", s.DOMAINS)
def test_every_move_and_rejection_replayed(domain):
    with np.load(RAW / domain / "shots.npz") as z:
        bank = dict(z)
    anchors, mass, p, h, l0 = (bank[k] for k in ("anchors", "mass", "p", "h", "length"))
    op = tr.Transport(anchors, p, h, mass)
    assert np.max(abs(op.rot @ op.rot.transpose(0, 2, 1) - np.eye(3))) < 1e-12
    np.testing.assert_allclose(np.linalg.det(op.rot), 1.0, atol=1.0e-12, rtol=0)
    for k, sign in enumerate((1, -1)):
        np.testing.assert_allclose(op.apply(anchors[k], sign), anchors[1 - k], atol=1.0e-9, rtol=0)
    ca, pairs, _, _, _, _, old = tr.inputs(domain)
    records = s.rows(RAW / domain / "shots.csv")
    checked, ledger = s.domain_audit(RAW, domain)
    for r, v, x, y in zip(records, checked, bank["x"], bank["y"], strict=True):
        k, j, t = (int(r[key]) for key in ("k", "trial", "fs"))
        seed, u = tr.random(domain, k, j)
        assert float(r["u"]) == u[s.TIMES.index(t)]
        assert int(r["seed"]) == (seed if t < 500 else 0)
        if t == 500:
            assert np.max(abs(old[k, j - 8] - x)) < 1.0e-5
        current = int(tr.f.label(tr.f.distances(x[ca], pairs)))
        dest = int(tr.f.label(tr.f.distances(y[ca], pairs)))
        assert np.max(abs(np.linalg.norm(x[h] - x[p], axis=1) - l0)) < 1.0e-9
        np.testing.assert_allclose(op.apply(x, current) if current else x, y, atol=1.0e-13, rtol=0)
        if current:
            np.testing.assert_allclose(op.apply(y, -current), x, atol=1.0e-9, rtol=0)
        change = op.metric(y) - op.metric(x)
        ratio = (float(r["e0"]) - float(r["e1"])) / tr.f.RT + change
        assert change == pytest.approx(v["log_metric"], abs=1.0e-11)
        assert v["accepted"] == int(
            current * dest == -1 and float(r["u"]) < np.exp(min(0.0, ratio))
        )
        if v["supported"]:
            np.testing.assert_allclose(op.apply(y, dest), x, atol=1.0e-9, rtol=0)
            assert v["log_flow_residual"] < 1.0e-10
        else:
            assert v["log_accept"] is None and v["accepted"] == 0
    assert ledger["total_s"] > 0


def test_gram_correction_matches_full_constraint_jacobian():
    # Construct J explicitly once per domain to check signs, owner indexing and mass factors.
    for d in s.DOMAINS:
        with np.load(RAW / d / "shots.npz") as z:
            p, h, mass = z["p"], z["h"], z["mass"]
            coords = np.stack((z["x"][3], z["y"][3]))
        determinants = []
        for x in coords:
            gradient = np.zeros((len(h), len(x), 3))
            direction = tr.unit(x[h] - x[p])
            gradient[np.arange(len(h)), h] = direction
            gradient[np.arange(len(h)), p] = -direction
            jac = (gradient / np.sqrt(mass)[None, :, None]).reshape(len(h), -1)
            sign, logdet = np.linalg.slogdet(jac @ jac.T)
            assert sign == 1
            determinants.append(logdet / 2)
        expected = s.log_metric(coords, p, h, mass)
        np.testing.assert_allclose(expected, determinants, rtol=0, atol=1.0e-10)
        assert abs(expected[1] - expected[0]) > 1.0e-10


def test_v31_axes_by_original_project_method():
    for domain in s.DOMAINS:
        with np.load(RAW / domain / "shots.npz") as z:
            coords = np.concatenate((z["x"], z["y"]))
        labels, actual = s.labels_and_axes(domain, coords)
        ca, pairs, *_ = tr.inputs(domain)
        other = s.ref.contact_pairs(len(ca), pairs)
        axes = [s.ref.axis(x, pairs, other)[1] for x in s.ref.load_held(domain)]
        for i, (x, side) in enumerate(zip(coords, labels, strict=True)):
            if side:
                original = [s.ref.project(x[ca], other, c, int(side)) for c in axes]
                np.testing.assert_allclose(actual[i], original, rtol=0, atol=1.0e-11)
            else:
                assert np.isnan(actual[i]).all()


def test_gate_requires_both_directions_in_same_domain():
    a = dict(source="open", accepted=1, accepted_axes=1, supported=1)
    b = dict(source="closed", accepted=1, accepted_axes=0, supported=1)
    assert not s.gate([a, a])["both_accepted"]
    assert s.gate([a, b])["both_accepted"] and not s.gate([a, b])["both_accepted_axes"]


def test_archived_breakdown(tmp_path):
    tables = s.run(RAW, tmp_path / "score")
    for name, data in tables.items():
        expected = s.rows(HERE / "analysis" / (name + ".csv"))
        for old, new in zip(expected, data, strict=True):
            assert old.keys() == new.keys()
            for k, value in new.items():
                if value is None:
                    assert old[k] == ""
                elif isinstance(value, str):
                    assert old[k] == value
                else:
                    assert float(old[k]) == pytest.approx(value, abs=1.0e-10, rel=1.0e-12)
    summary = tables["summary"]
    assert [r["n"] for r in summary] == [48, 48, 48, 48, 12]
    assert [r["supported"] for r in summary] == [48, 48, 48, 46, 7]
    assert [r["accepted"] for r in summary] == [39, 8, 0, 0, 0]
    assert [r["accepted_axes"] for r in summary] == [13, 1, 0, 0, 0]
    assert [r["domains_both_accepted"] for r in summary] == [3, 1, 0, 0, 0]
    assert [r["domains_both_accepted_axes"] for r in summary] == [1, 0, 0, 0, 0]
    assert all(r["accept_changed"] == 0 for r in summary)
    geometry.run(RAW, tmp_path / "strain")
    for file in ("checks.csv", "summary.csv"):
        assert s.rows(tmp_path / "strain" / file) == s.rows(HERE / "strain" / file)


def test_proposal_alignment_excludes_antiparallel():
    with pytest.raises(ValueError):
        tr.align(np.eye(3), -np.eye(3))
