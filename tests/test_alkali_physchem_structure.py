"""Static geometry checks on compact coordinate fixtures."""

import importlib
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"
SEQUENCE = "KAGD"


@pytest.fixture
def api(monkeypatch):
    pytest.importorskip("Bio.PDB")
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return importlib.import_module("alkali_physchem_structure")


def pdb_fixture(path, chains=("A",), *, omit=(), declared=False):
    residues = [
        ("LYS", "N CA C O CB CG CD CE NZ", 0.0),
        ("ALA", "N CA C O CB", 8.0),
        ("GLY", "N CA C O", 16.0),
        ("ASP", "N CA C O CB CG OD1 OD2", 3.0),
    ]
    records = []
    if declared:
        records.extend(f"SEQRES   1 {chain}    4  LYS ALA GLY ASP\n" for chain in chains)
    for index, chain in enumerate(chains):
        for position, (aa, atom_names, start) in enumerate(residues, 1):
            for offset, atom in enumerate(atom_names.split()):
                if (position, atom) in omit or (position, "*") in omit:
                    continue
                x, y, z = (start + offset * 0.15, index * 3.6 + offset * 0.07, offset * 0.3)
                records.append(
                    f"ATOM  {len(records) + 1:5d} {atom:^4} {aa} {chain}{position:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{20.0:6.2f}          {atom[0]:>2}\n"
                )
    path.write_text("".join(records) + "END\n", encoding="utf-8")
    return path


def options(path, mapping=None, assembly=None):
    return {
        "path": str(path),
        "source": "Synthetic coordinate test fixture",
        "chain_map": mapping or {"A": "query"},
        "biological_assembly": assembly,
    }


def test_same_coordinates_give_same_sasa_and_different_charge_products(api, tmp_path):
    path = pdb_fixture(tmp_path / "fixture.pdb")
    reference = api.build_structure_report({"query": SEQUENCE}, {}, options(path), 7, 7)
    alkaline = api.build_structure_report({"query": SEQUENCE}, {}, options(path), 12, 7)
    shape = reference["physical_shape"]
    (chain,) = shape["chains"]
    assert shape["status"] == "calculated"
    assert chain["residues_with_complete_heavy_atoms"] == 4
    assert chain["residues"][0]["relative_sasa"] > 0
    assert chain["observed_hydrophobic_sidechain_sasa_a2"] > 0
    assert alkaline["physical_shape"]["chains"] == shape["chains"]
    (contact,) = shape["intra_chain_charge_contacts"]
    assert contact["first"]["position"] == 1 and contact["second"]["position"] == 4
    assert contact["sidechain_charge_product_e2"] < -0.9
    assert contact["delta_sidechain_charge_product_e2"] == 0
    (high_ph,) = alkaline["physical_shape"]["intra_chain_charge_contacts"]
    assert high_ph["delta_sidechain_charge_product_e2"] > 0.9
    assert shape["retained_fraction"] is None
    assert alkaline["physical_assembly"]["status"] == "requires_declared_biological_assembly"
    assert reference["coordinate_source"]["sha256"] == alkaline["coordinate_source"]["sha256"]


def test_structural_contacts_respect_explicit_site_pka(api, tmp_path):
    from alkali_physchem_charge import build_charge_report

    path = pdb_fixture(tmp_path / "charge.pdb")
    query = {"query": SEQUENCE}
    override = {
        "chain_id": "query",
        "position": 1,
        "residue": "K",
        "pka": None,
        "source": "Synthetic neutral-site regression input",
    }
    charge = build_charge_report(query, {}, {}, {"pka_overrides": [override]}, 10)
    report = api.build_structure_report(query, {}, options(path), 10, 7, charge_report=charge)
    (contact,) = report["physical_shape"]["intra_chain_charge_contacts"]
    assert contact["sidechain_charge_product_e2"] == 0
    assert contact["reference_sidechain_charge_product_e2"] == 0
    assert report["methods"]["contacts"]["pka_basis"] == "query_charge_report"


def test_alternate_atoms_use_one_coherent_residue(api, tmp_path):
    path = pdb_fixture(tmp_path / "alternate.pdb")
    records = []
    for line in path.read_text().splitlines():
        atom, residue = line[12:16].strip(), line[22:26].strip()
        if residue != "1" or atom not in {"CE", "NZ"}:
            records.append(line)
            continue
        occupancy_a = 0.75 if atom == "CE" else 0.35
        near = float(line[30:38])
        for alt, distant, occupancy in (
            ("A", atom == "NZ", occupancy_a),
            ("B", atom == "CE", 1.0 - occupancy_a),
        ):
            x = near + 25.0 if distant else near
            records.append(
                f"{line[:16]}{alt}{line[17:30]}{x:8.3f}{line[38:54]}{occupancy:6.2f}{line[60:]}"
            )
    path.write_text("\n".join(records) + "\n", encoding="utf-8")
    shape = api.build_structure_report({"query": SEQUENCE}, {}, options(path), 10, 7)[
        "physical_shape"
    ]
    (chain,) = shape["chains"]
    assert chain["residues"][0]["coordinate_altloc"] == "A"
    assert chain["residues"][0]["status"] == "calculated"
    assert chain["alternate_atom_residues"] == 1
    # Per-atom highest occupancy would choose B's nearby NZ and invent a Lys–Asp contact.
    assert not shape["intra_chain_charge_contacts"]


def test_require_explicit_biological_assembly_and_matching_copies(api, tmp_path):
    path = pdb_fixture(tmp_path / "dimer.pdb", ("A", "B"))
    declared = {"id": "1", "source": "Fixture coordinates are already a dimer assembly"}
    mapping = {"A": "query", "B": "query"}
    structure = options(path, mapping=mapping, assembly=declared)
    query = {"query": SEQUENCE}
    assert (
        api.build_structure_report(query, {}, structure, 10, 7)["physical_assembly"]["status"]
        == "requires_explicit_stoichiometry"
    )
    assert (
        api.build_structure_report(query, {"query": 3}, structure, 10, 7)["physical_assembly"][
            "status"
        ]
        == "stoichiometry_mismatch"
    )
    assembly = api.build_structure_report(query, {"query": 2}, structure, 10, 7)[
        "physical_assembly"
    ]
    assert assembly["status"] == "calculated"
    assert assembly["buried_sasa_a2"] > 0
    assert assembly["inter_chain_charge_contacts"]
    assert all(
        row["first"]["chain_id"] == row["second"]["chain_id"] == "query"
        and row["first"]["structure_chain_id"] != row["second"]["structure_chain_id"]
        for row in assembly["inter_chain_charge_contacts"]
    )
    assert assembly["retained_fraction"] is None
    extra = pdb_fixture(tmp_path / "additional-chain.pdb", ("A", "B", "C"))
    structure["path"] = str(extra)
    assembly = api.build_structure_report(query, {"query": 2}, structure, 10, 7)[
        "physical_assembly"
    ]
    assert assembly["status"] == "unmapped_assembly_chain"
    assert assembly["buried_sasa_a2"] is None
    path.write_text("SEQRES   1 C    4  LYS ALA GLY ASP\n" + path.read_text())
    structure["path"] = str(path)
    assert (
        api.build_structure_report(query, {"query": 2}, structure, 10, 7)["physical_assembly"][
            "status"
        ]
        == "unmapped_assembly_chain"
    )


def test_partial_geometry_needs_declared_full_sequence(api, tmp_path):
    query = {"query": SEQUENCE}
    missing = ((1, "NZ"), (3, "*"))
    with_header = pdb_fixture(tmp_path / "with-seqres.pdb", omit=missing, declared=True)
    without_header = pdb_fixture(tmp_path / "without-seqres.pdb", omit=missing)
    result = api.build_structure_report(query, {}, options(with_header), 10, 7)
    (chain,) = result["physical_shape"]["chains"]
    assert chain["status"] == "partial_geometry"
    assert chain["residues"][0]["status"] == "partial_atoms"
    assert chain["residues"][0]["relative_sasa"] is None
    assert chain["residues"][2]["status"] == "no_coordinates"
    assert chain["residues"][3]["position"] == 4
    assert result["physical_shape"]["intra_chain_charge_contacts"] == []
    assert (
        api.build_structure_report(query, {}, options(without_header), 10, 7)["physical_shape"][
            "status"
        ]
        == "structure_mapping_unavailable"
    )
    incomplete = api.build_structure_report({"query": "KAXD"}, {}, options(with_header), 10, 7)
    assert incomplete["physical_shape"]["status"] == "structure_mapping_unavailable"

    ambiguous = pdb_fixture(tmp_path / "repeat.pdb", omit=((3, "*"),), declared=True)
    ambiguous.write_text(
        ambiguous.read_text().replace("4  LYS ALA GLY ASP", "5  LYS ALA GLY ALA ASP")
    )
    result = api.build_structure_report({"query": "KAGAD"}, {}, options(ambiguous), 10, 7)
    assert result["physical_shape"]["status"] == "structure_mapping_unavailable"
    assert "ambiguous residue mapping" in result["reason"]


def test_mmcif_label_coordinates_match_with_known_missing_residue(api, tmp_path):
    from Bio.PDB import MMCIFIO, PDBParser
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    pdb = pdb_fixture(tmp_path / "gap.pdb", omit=((3, "*"),))
    path = tmp_path / "gap.cif"
    writer = MMCIFIO()
    writer.set_structure(PDBParser(QUIET=True).get_structure("gap", pdb))
    writer.save(str(path))
    content = MMCIF2Dict(path)
    content["_entity_poly.entity_id"] = ["1"]
    content["_entity_poly.pdbx_seq_one_letter_code_can"] = [SEQUENCE]
    content["_struct_asym.id"] = ["A"]
    content["_struct_asym.entity_id"] = ["1"]
    for index, original in enumerate(content["_atom_site.auth_seq_id"]):
        content["_atom_site.label_seq_id"][index] = original
        content["_atom_site.auth_asym_id"][index] = "AUTH"
    writer.set_dict(content)
    writer.save(str(path))
    result = api.build_structure_report({"query": SEQUENCE}, {}, options(path), None, 7)
    assert result["coordinate_source"]["chain_id_scheme"] == "label_asym_id"
    (chain,) = result["physical_shape"]["chains"]
    assert chain["residues"][2]["status"] == "no_coordinates"
    assert chain["residues"][3]["residue"] == "D"

    for index, position in enumerate(content["_atom_site.label_seq_id"]):
        if position == "2":
            content["_atom_site.group_PDB"][index] = "HETATM"
            content["_atom_site.label_comp_id"][index] = "UNK"
    writer.set_dict(content)
    writer.save(str(path))
    result = api.build_structure_report({"query": SEQUENCE}, {}, options(path), None, 7)
    assert result["physical_shape"]["status"] == "structure_mapping_unavailable"
    assert "modified residues" in result["reason"]


def test_incorrect_heavy_atom_element_is_unavailable(api, tmp_path):
    path = pdb_fixture(tmp_path / "element.pdb")
    records = [
        line[:76] + "HG" if line[12:16].strip() == "CB" and line[22:26].strip() == "2" else line
        for line in path.read_text().splitlines()
    ]
    path.write_text("\n".join(records) + "\n", encoding="utf-8")
    result = api.build_structure_report({"query": SEQUENCE}, {}, options(path), 10, 7)
    (chain,) = result["physical_shape"]["chains"]
    assert chain["residues"][1]["status"] == "partial_atoms"
    assert chain["residues"][1]["relative_sasa"] is None
