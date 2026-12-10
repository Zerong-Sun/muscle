"""Published Z-domain sequences and the protein-score order checks."""

from importlib import import_module
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"


@pytest.fixture
def literature(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return import_module("alkali_lability_literature")


@pytest.fixture
def scored(literature):
    pytest.importorskip("Bio")
    if not literature.Z_STRUCTURE.is_file():
        pytest.skip("Z domain coordinates are not in the repository")
    return literature


def test_z_domain_differs_from_b_only_by_the_two_published_substitutions(literature):
    differences = [
        (index + 1, left, right)
        for index, (left, right) in enumerate(
            zip(literature.B_DOMAIN, literature.Z_DOMAIN, strict=True)
        )
        if left != right
    ]
    assert differences == [(1, "A", "V"), (29, "G", "A")]


def test_patent_monomers_replay_onto_the_reconstructed_zvar_parent(literature):
    restored = literature.apply_mutations(literature.ZVAR, ["N11E"])
    assert restored == literature.PATENT_MONOMERS["Zvar(N11E)"]
    omitted_asparagine = "Zvar(Q9A, N11K, H18K, S33K, D37E, A42R, N43A, L44I, K50R, L51Y)"
    for name, sequence in literature.PATENT_MONOMERS.items():
        tokens = literature.mutation_key(name)
        if name == omitted_asparagine:
            tokens = (*tokens, "N28A")
        assert literature.apply_mutations(literature.ZVAR, tokens) == sequence


def test_z_context_callers_do_not_share_the_cached_object(scored):
    first = scored.z_context()
    first["protection"].clear()
    assert scored.z_context()["protection"]


def test_linhult_order_matches_only_the_asparagine_removals_that_raise_tolerance(scored):
    literature = scored
    linhult = {
        (row["more_tolerant"], row["less_tolerant"]): row
        for row in literature.directional_pairs()
        if row["source"] == "Linhult 2004"
    }
    assert linhult[("Z(N23T)", "Z")]["correct"]
    assert linhult[("Z(F30A,N23T)", "Z(F30A)")]["correct"]
    assert linhult[("Z(F30A,N28A)", "Z(F30A)")]["correct"]
    # F30 is a buried hydrophobe. Replacing it with Ala spends burial energy and
    # the parent scores as more stable, without using the reported 3.5 kcal/mol.
    f30a = linhult[("Z", "Z(F30A)")]
    assert f30a["correct"]
    assert f30a["more_score"] < f30a["less_score"]
    # N21A still scores as the more stable chain. Losing the N52 hydrogen bond does
    # not outweigh deleting that slow Asn, and the coefficients are not adjusted for it.
    n21 = linhult[("Z(F30A)", "Z(F30A,N21A)")]
    assert not n21["correct"]
    assert n21["more_score"] > n21["less_score"]
    assert all(not row["correct"] for row in literature.null_pairs())


def test_table2_parent_is_more_labile_but_mutant_ranks_are_not_all_correct(scored):
    literature = scored
    points = literature.table2_rank()["points"]
    parent = next(row for row in points if row["name"] == "Zvar")
    mutants = [row for row in points if row["name"] != "Zvar"]
    assert mutants
    assert all(row["protein_score"] < parent["protein_score"] for row in mutants)
    assert all(row["remaining_percent"] > parent["remaining_percent"] for row in mutants)
    order = literature.accuracy(literature.capacity_order(points))
    assert order["correct"] < order["total"]
