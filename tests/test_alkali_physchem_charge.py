"""Check sequence charge math, coordinate overrides and coverage gates."""

import math
from importlib import import_module
from pathlib import Path

import pytest


@pytest.fixture
def charge(monkeypatch):
    scripts = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"
    monkeypatch.syspath_prepend(str(scripts))
    return import_module("alkali_physchem_charge")


def test_sidechain_signs_and_numeric_extrema(charge):
    assert charge.charge_by_position("DA", 3.9) == pytest.approx([-0.5, 0])
    assert charge.charge_by_position("KX", 10.8) == [0.5, None]
    assert charge.charge_by_position("DR", -1e308) == [0, 1]
    assert charge.charge_by_position("DR", 1e308) == [-1, 0]
    assert charge.charge_by_position("D", 12, pka={"D": 12}) == [-0.5]


def test_asp_charge_distinguishes_local_and_terminal_groups(charge):
    model = charge.build_charge_report({"A": "D" * 24}, {}, {}, {}, 10)
    expected_local = -24 / (1 + 10 ** (3.9 - 10))
    expected_total = expected_local + 1 / (1 + 10 ** (10 - 7.5)) - 1 / (1 + 10 ** (3.6 - 10))
    row = model["chains"]["A"]
    assert row["known_de_sidechain_charge_e"] == pytest.approx(expected_local)
    assert row["net_charge_e"] == pytest.approx(expected_total)
    assert row["net_charge_per_100_residues_e"] == pytest.approx(100 * expected_total / 24)
    assert row["delta_charge_e"] == pytest.approx(row["net_charge_e"] - row["reference_charge_e"])
    assert 2 < row["estimated_isoelectric_point_ph"] < 3
    assert row["sites"][23]["position"] == 24
    assert row["termini"]["n"]["status"] == "assumed_free"
    assert model["complex"]["net_charge_e"] is None
    assert model["complex"]["status"] == "chain_stoichiometry_unavailable"


def test_declared_ends_and_stoichiometry(charge):
    model = charge.build_charge_report(
        {"A": "A", "B": "A"},
        {"A": 2, "B": 1},
        {"A": {"n": "n-acetylated", "c": "free carboxylate"}, "B": {"c": "c-amidated"}},
        {"reference_ph": 6.1},
        6.1,
    )
    first, second = model["chains"].values()
    assert first["termini"]["n"]["charge_e"] == 0
    assert second["termini"]["c"]["charge_e"] == 0
    assert first["net_charge_e"] < 0 < second["net_charge_e"]
    assert first["estimated_isoelectric_point_ph"] is None
    assert second["estimated_isoelectric_point_ph"] is None
    assert model["complex"]["net_charge_e"] == pytest.approx(
        2 * first["net_charge_e"] + second["net_charge_e"]
    )
    assert model["complex"]["delta_charge_e"] == 0
    assert charge.build_charge_report({"A": "A"}, {}, {}, {}, 8)["chains"]["A"][
        "estimated_isoelectric_point_ph"
    ] == pytest.approx(5.55)


def test_charge_matches_published_emboss_reference(charge):
    # The fixed-pKa model depends on residue composition rather than residue ordering.
    # The counts and expected values come from the original iep LACI_ECOLI example.
    # https://emboss.sourceforge.net/apps/release/6.6/emboss/apps/iep.html
    counts = {"A": 280, "C": 3, "D": 17, "E": 15, "H": 7, "K": 11, "R": 19, "Y": 8}
    sequence = "".join(residue * count for residue, count in counts.items())
    pairs = [
        (1, 37.96),
        (4, 21.15),
        (7, -0.63),
        (9, -5.99),
        (10, -11.01),
        (11, -20.42),
        (12, -28.81),
        (14, -43.41),
    ]
    for ph, expected in pairs:
        row = charge.build_charge_report({"A": sequence}, {}, {}, {}, ph)["chains"]["A"]
        assert row["net_charge_e"] == pytest.approx(expected, abs=0.005)
        assert row["estimated_isoelectric_point_ph"] == pytest.approx(6.8385, abs=0.00005)


def test_position_overrides_and_missing_information(charge):
    options = {
        "pka_overrides": [
            {"chain_id": "A", "position": 1, "residue": "C", "pka": None, "source": "Cystine"},
            {"chain_id": "A", "position": 3, "residue": "K", "pka": 10, "source": "Example"},
        ]
    }
    model = charge.build_charge_report(
        {"A": "CXK"}, {"A": 1}, {"A": {"n": "form unspecified"}}, options, 10
    )
    row = model["chains"]["A"]
    assert row["unknown_residue_positions"] == [2]
    assert row["termini"]["n"]["status"] == "unsupported_terminal_chemistry"
    assert row["net_charge_e"] is None
    assert row["estimated_isoelectric_point_ph"] is None
    assert model["complex"]["status"] == "partial_charge"
    assert row["sites"][0]["status"] == "non_titratable"
    assert row["sites"][0]["charge_e"] == 0
    assert row["sites"][1]["charge_e"] == pytest.approx(0.5)
    assert row["sites"][1]["pka_source"] == "Example"


def test_missing_ph_preserves_reference_without_using_it_as_exposure(charge):
    model = charge.build_charge_report({"A": "K"}, {"A": 1}, {}, {"reference_ph": 7}, None)
    row = model["chains"]["A"]
    assert model["status"] == "ph_unavailable"
    assert row["net_charge_e"] is None
    assert math.isfinite(row["reference_charge_e"])
    assert row["sites"][0]["protonated_fraction"] is None
    assert model["complex"]["status"] == "ph_unavailable"
    assert charge.build_charge_report({}, {}, {}, {}, 10)["status"] == "sequence_unavailable"
    assert charge.build_charge_report({"A": "KX"}, {}, {}, {}, None)["status"] == "partial_charge"


def test_isoelectric_points_at_model_domain_endpoints(charge):
    assert charge.isoelectric_point([(-1.0, 1), (1.0, -1)]) == 0
    assert charge.isoelectric_point([(13.0, 1), (15.0, -1)]) == 14
    assert charge.isoelectric_point([(-1000.0, -1)]) is None
    assert charge.isoelectric_point([(None, 1), (None, -1)]) is None


@pytest.mark.parametrize("copies", [10**308, 10**309])
def test_unrepresentable_stoichiometric_charge_is_rejected(charge, copies):
    with pytest.raises(ValueError, match="unrepresentable complex charge"):
        charge.build_charge_report({"A": "DDD"}, {"A": copies}, {}, {}, 10)


def test_charge_does_not_silently_ignore_option_typo(charge):
    with pytest.raises(ValueError, match="Unknown physchem.charge options: ref_ph"):
        charge.build_charge_report({"A": "D"}, {}, {}, {"ref_ph": 10}, 10)


@pytest.mark.parametrize("ph", ["10", True, float("inf"), float("nan")])
def test_invalid_ph_rejected(charge, ph):
    with pytest.raises(ValueError, match="pH"):
        charge.build_charge_report({"A": "K"}, {}, {}, {}, ph)


def test_coordinate_override_requires_identity_and_provenance(charge):
    entry = {"chain_id": "A", "position": 1, "residue": "K", "pka": 8, "source": "Example"}
    for invalid in [
        {**entry, "position": True},
        {**entry, "position": 2},
        {**entry, "residue": "D"},
        {**entry, "source": " "},
    ]:
        with pytest.raises(ValueError, match="pKa override"):
            charge.build_charge_report({"A": "K"}, {}, {}, {"pka_overrides": [invalid]}, 8)
    with pytest.raises(ValueError, match="Repeated"):
        charge.build_charge_report({"A": "K"}, {}, {}, {"pka_overrides": [entry, entry]}, 8)
