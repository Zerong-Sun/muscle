"""Helix and hydrogen-bond retardation follows the transcribed published wording."""

from importlib import import_module
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"
Z_STRUCTURE = (
    Path(__file__).resolve().parents[1] / "datasets/alkaliprotein/validation/2spz_model0.pdb"
)
Z_SEQUENCE = "VDNKFNKEQQNAFYEILHLPNLNEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK"


@pytest.fixture
def protection(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return import_module("alkali_structure_protection")


@pytest.fixture
def z_chain():
    pytest.importorskip("Bio")
    from Bio.PDB import PDBParser

    path = Z_STRUCTURE
    if not path.exists():
        pytest.skip("Z domain coordinates are not in the repository")
    parser = PDBParser(QUIET=True)
    return parser.get_structure("z", str(path))[0]["A"]


def test_only_the_readable_observations_are_declared(protection):
    assert set(protection.describe()) == {"S1", "S2", "S3", "S6", "S7", "S8"}


def test_helix_position_follows_the_published_counting(protection):
    segments = [(7, 18)]
    assert protection.helix_observations(7, segments) == {"S1": 1}
    assert protection.helix_observations(9, segments) == {"S1": 3}
    assert protection.helix_observations(11, segments) == {"S3": 1}
    assert protection.helix_observations(18, segments) == {"S2": 1}
    assert protection.helix_observations(16, segments) == {"S2": 3}
    assert protection.helix_observations(21, segments) == {}


def test_retardation_never_speeds_an_asparagine_up(protection):
    assert protection.retardation_factor({}) == 1.0
    assert protection.retardation_factor({"S6": 1}) > 1
    assert protection.retardation_factor({"S3": 1}) > protection.retardation_factor({"S1": 3})
    with pytest.raises(ValueError):
        protection.retardation_factor({"S10": 1})
    with pytest.raises(ValueError):
        protection.retardation_factor({"S1": 1, "S3": 1})


def test_z_domain_helices_and_asparagine_protection(protection, z_chain):
    assert protection.helix_segments(z_chain) == [(7, 18), (25, 36), (42, 55)]
    found = protection.chain_protection(z_chain, Z_SEQUENCE)
    assert set(found) == {3, 6, 11, 21, 23, 28, 43, 52}
    # Asn23 sits in the loop Linhult identified and is the least protected site.
    assert min(found, key=lambda key: found[key]["retardation_factor"]) == 23
    # The buried helical asparagines are the strongly protected ones.
    for position in (11, 28, 52):
        assert found[position]["observations"]["S3"] == 1
        assert found[position]["retardation_factor"] > 100
    # Asn6's successor nitrogen donates to the side chain, so that bond is S6 and the
    # nitrogen is still occupied. It is not also entered as S8.
    assert found[6]["successor_nitrogen_bonded"]
    assert "S8" not in found[6]["observations"]


def test_asn21_and_asn52_hold_the_published_hydrogen_bond_pair(protection, z_chain):
    found = protection.chain_protection(z_chain, Z_SEQUENCE)
    partners = {
        name: {row["position"] for row in rows} for name, rows in found[52]["partners"].items()
    }
    assert 21 in partners["S6"] | partners["S7"]
    assert 52 in {row["position"] for rows in found[21]["partners"].values() for row in rows}
    without = protection.mutant_protection(found, {21})
    assert 21 not in without
    assert without[52]["retardation_factor"] < found[52]["retardation_factor"]
    # Removing a side chain elsewhere leaves the pair alone.
    assert protection.mutant_protection(found, {6})[52]["retardation_factor"] == pytest.approx(
        found[52]["retardation_factor"]
    )


def test_burial_cost_applies_to_a_hydrophobic_core_residue_only(protection, z_chain):
    buried = protection.burial_fractions(z_chain, Z_SEQUENCE)
    phenylalanine = protection.destabilization_rt({30: "A"}, Z_SEQUENCE, buried)
    asparagine = protection.destabilization_rt({21: "A"}, Z_SEQUENCE, buried)
    kcal = phenylalanine * protection.GAS_CONSTANT_KCAL * protection.TEMPERATURE_K
    assert asparagine == 0
    assert buried[30] > buried[23]
    # The reported 3.5 kcal/mol is an external check, not a value this term was fit to.
    assert 0 < kcal < 3.5


def _bond(
    donor_position,
    donor_atom,
    donor_sidechain,
    acceptor_position,
    acceptor_atom,
    acceptor_sidechain,
    distance,
):
    return {
        "donor_position": donor_position,
        "donor_atom": donor_atom,
        "donor_sidechain": donor_sidechain,
        "acceptor_position": acceptor_position,
        "acceptor_atom": acceptor_atom,
        "acceptor_sidechain": acceptor_sidechain,
        "distance_a": distance,
    }


def test_s8_excludes_a_bond_already_counted_on_the_side_chain(protection):
    bonds = [
        _bond(22, "N", False, 21, "OD1", True, 2.9),
        _bond(22, "N", False, 18, "O", False, 3.1),
    ]
    found = protection.asparagine_bond_observations(21, bonds, successor_position=22)
    assert found["S6"] == [{"position": 22, "sidechain": False}]
    assert found["S8"] == [{"position": 18, "sidechain": False}]
    occupied = protection.successor_donor_bonds(21, bonds)
    assert occupied == [
        {"position": 21, "sidechain": True},
        {"position": 18, "sidechain": False},
    ]


def test_an_extra_bond_keeps_the_shorter_partners(protection):
    bonds = [
        _bond(4, "N", False, 21, "OD1", True, 3.2),
        _bond(9, "OG", True, 21, "OD1", True, 2.1),
        _bond(8, "ND2", True, 21, "OD1", True, 2.4),
    ]
    found = protection.asparagine_bond_observations(21, bonds, successor_position=22)
    assert found["S6"] == [
        {"position": 9, "sidechain": True},
        {"position": 8, "sidechain": True},
    ]


def test_successor_nitrogen_stays_occupied_after_an_unrelated_substitution(protection):
    entry = {
        "observations": {"S6": 1},
        "partners": {"S6": [{"position": 22, "sidechain": False}]},
        "successor_bonds": [{"position": 21, "sidechain": True}],
        "successor_nitrogen_bonded": True,
    }
    kept = protection.mutant_protection({21: entry}, {6})
    assert kept[21]["successor_nitrogen_bonded"]
    lost = protection.mutant_protection(
        {21: {**entry, "successor_bonds": [{"position": 49, "sidechain": True}]}},
        {49},
    )
    assert not lost[21]["successor_nitrogen_bonded"]


def test_a_residue_is_never_hydrogen_bonded_to_itself(protection, z_chain):
    for bond in protection.hydrogen_bonds(z_chain):
        assert bond["donor_position"] != bond["acceptor_position"]
        if abs(bond["donor_position"] - bond["acceptor_position"]) == 1:
            assert bond["donor_sidechain"] or bond["acceptor_sidechain"]
        assert bond["distance_a"] <= protection.HYDROGEN_BOND_MAX_A
