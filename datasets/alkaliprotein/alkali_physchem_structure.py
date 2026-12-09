"""Static solvent-accessibility and charge-contact descriptors of matched structures."""

from collections import Counter
from copy import deepcopy
from functools import lru_cache
from hashlib import sha256
from io import StringIO
from math import dist, fsum, isfinite
from pathlib import Path

# Tien et al., allowed-region theoretical residue maxima, in square angstroms.
MAX_ASA = dict(
    zip(
        "ARNDCEQGHILKMFPSTWYV",
        (
            129,
            274,
            195,
            193,
            167,
            223,
            225,
            104,
            224,
            197,
            201,
            236,
            224,
            240,
            159,
            155,
            172,
            285,
            263,
            174,
        ),
        strict=True,
    )
)
SIDECHAIN = {
    "A": "CB",
    "R": "CB CG CD NE CZ NH1 NH2",
    "N": "CB CG OD1 ND2",
    "D": "CB CG OD1 OD2",
    "C": "CB SG",
    "Q": "CB CG CD OE1 NE2",
    "E": "CB CG CD OE1 OE2",
    "G": "",
    "H": "CB CG ND1 CD2 CE1 NE2",
    "I": "CB CG1 CG2 CD1",
    "L": "CB CG CD1 CD2",
    "K": "CB CG CD CE NZ",
    "M": "CB CG SD CE",
    "F": "CB CG CD1 CD2 CE1 CE2 CZ",
    "P": "CB CG CD",
    "S": "CB OG",
    "T": "CB OG1 CG2",
    "W": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    "Y": "CB CG CD1 CD2 CE1 CE2 CZ OH",
    "V": "CB CG1 CG2",
}
ATOM_NAMES = {aa: {"N", "CA", "C", "O", *atoms.split()} for aa, atoms in SIDECHAIN.items()}
HYDROPHOBIC = frozenset("AVILMFW")
ION_ATOMS = {
    "D": ("OD1", "OD2"),
    "E": ("OE1", "OE2"),
    "H": ("ND1", "NE2"),
    "K": ("NZ",),
    "R": ("NH1", "NH2"),
    "C": ("SG",),
    "Y": ("OH",),
}
CONTACT_CUTOFF_A = 4.5
SASA_POINTS = 240
SASA_PROBE_A = 1.4


class StructureMismatch(ValueError):
    """A supplied structure cannot identify the requested construct or geometry."""


def text_option(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"physchem.structure.{name} requires nonempty text")
    return value


def subsequence_positions(observed, expected):
    starts = []
    cursor = 0
    for residue in observed:
        cursor = expected.find(residue, cursor)
        if cursor < 0:
            raise StructureMismatch("PDB coordinate sequence differs from the declared sequence")
        starts.append(cursor + 1)
        cursor += 1
    limit = len(expected)
    for residue, position in zip(reversed(observed), reversed(starts), strict=True):
        limit = expected.rfind(residue, 0, limit)
        if limit + 1 != position:
            raise StructureMismatch("PDB partial chain has an ambiguous residue mapping")
    return starts


def parse_coordinates(content, fmt, model_index):
    from Bio.PDB import MMCIFParser, PDBParser
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    from Bio.SeqIO.PdbIO import PdbSeqresIterator

    handle = StringIO(content.decode("utf-8"))
    if fmt == "mmcif":
        parser = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False)
        doc = MMCIF2Dict(handle)
        entity_sequence = {
            entity: "".join(sequence.split())
            for entity, sequence in zip(
                doc.get("_entity_poly.entity_id", ()),
                doc.get("_entity_poly.pdbx_seq_one_letter_code_can", ()),
                strict=True,
            )
        }
        declared = {
            chain: entity_sequence[entity]
            for chain, entity in zip(
                doc.get("_struct_asym.id", ()), doc.get("_struct_asym.entity_id", ()), strict=True
            )
            if entity in entity_sequence
        }
    else:
        parser = PDBParser(QUIET=True, PERMISSIVE=False)
        declared = {
            record.annotations["chain"]: str(record.seq) for record in PdbSeqresIterator(handle)
        }
    handle.seek(0)
    models = list(parser.get_structure("physchem", handle).get_models())
    if model_index >= len(models):
        raise StructureMismatch(f"Coordinate model_index {model_index} was not found")
    return models[model_index], declared


def mapped_positions(chain, expected, declared, fmt):
    from Bio.PDB.Polypeptide import is_aa, protein_letters_3to1

    if set(expected) - ATOM_NAMES.keys():
        raise StructureMismatch(f"Query for structure chain {chain.id!r} is not fully canonical")
    if fmt == "mmcif" and declared is not None:
        # A label-asym chain with declared polymer sequence has its own residue positions.
        residues = list(chain)
    else:
        residues = [res for res in chain if res.id[0] == " " or is_aa(res)]
    if not residues:
        raise StructureMismatch(f"Structure chain {chain.id!r} has no protein coordinates")
    if any(res.is_disordered() == 2 or res.resname not in protein_letters_3to1 for res in residues):
        raise StructureMismatch(f"Structure chain {chain.id!r} has alternate or modified residues")
    observed = "".join(protein_letters_3to1[res.resname] for res in residues)
    if declared is not None and declared != expected:
        raise StructureMismatch(f"Declared sequence for structure chain {chain.id!r} differs")
    if fmt == "mmcif" and declared is not None:
        positions = [res.id[1] for res in residues]
        if (
            len(set(positions)) != len(positions)
            or any(not 1 <= pos <= len(expected) for pos in positions)
            or any(expected[pos - 1] != aa for pos, aa in zip(positions, observed, strict=True))
        ):
            raise StructureMismatch(f"mmCIF residue positions for chain {chain.id!r} differ")
    elif observed == expected:
        positions = list(range(1, len(expected) + 1))
    elif declared is not None:
        positions = subsequence_positions(observed, expected)
    else:
        raise StructureMismatch(f"No exact full sequence match for structure chain {chain.id!r}")
    return dict(zip(positions, residues, strict=True))


def populated_heavy_atoms(residue, aa):
    expected = ATOM_NAMES[aa]
    by_alternate = {}
    for atom in residue.get_unpacked_list():
        if (
            (atom.name not in expected and atom.name != "OXT")
            or atom.element != atom.name[0]
            or atom.occupancy is None
            or not isfinite(atom.occupancy)
            or atom.occupancy <= 0
            or not all(isfinite(float(coord)) for coord in atom.coord)
        ):
            continue
        by_alternate.setdefault(atom.altloc.strip(), {})[atom.name] = atom
    common = by_alternate.pop("", {})
    if not by_alternate:
        return common, None

    def rank(label):
        atoms = by_alternate[label]
        coverage = len(expected & (common.keys() | atoms.keys()))
        mean_occupancy = fsum(atom.occupancy for atom in atoms.values()) / len(atoms)
        return -coverage, -mean_occupancy, label

    selected = min(by_alternate, key=rank)
    return {**common, **by_alternate[selected]}, selected


def protein_chain_geometry(chain, role, sequence, matched, sasa):
    # Remove nonprotein atoms and unoccupied atoms before calculating isolated-chain exposure.
    matched_ids = {residue.id for residue in matched.values()}
    for residue in list(chain):
        if residue.id not in matched_ids:
            chain.detach_child(residue.id)
    rows = []
    ion_atoms = []
    alternate_sites = 0
    for position, aa in enumerate(sequence, 1):
        residue = matched.get(position)
        atoms, alternate = populated_heavy_atoms(residue, aa) if residue is not None else ({}, None)
        if residue is not None:
            for name in list(residue.child_dict):
                residue.detach_child(name)
            if not atoms:
                chain.detach_child(residue.id)
            else:
                atoms = {name: atom.copy() for name, atom in atoms.items()}
                for atom in atoms.values():
                    residue.add(atom)
        complete = ATOM_NAMES[aa] <= atoms.keys()
        alternate_sites += alternate is not None
        rows.append(
            {
                "position": position,
                "residue": aa,
                "coordinate_residue": list(residue.id) if residue is not None else None,
                "status": "calculated"
                if complete
                else "partial_atoms"
                if atoms
                else "no_coordinates",
                **({"coordinate_altloc": alternate} if alternate is not None else {}),
                "sasa_a2": None,
                "relative_sasa": None,
            }
        )
        # Use only complete ionizable atom groups, avoiding artificial distances from missing atoms.
        site_atoms = ION_ATOMS.get(aa, ())
        if all(name in atoms for name in site_atoms):
            ion_atoms.extend(((chain.id, position), atoms[name]) for name in site_atoms)
    if not list(chain.get_atoms()):
        raise StructureMismatch(f"Structure chain {chain.id!r} has no occupied heavy atoms")
    sasa.compute(chain, level="R")
    observed_hydrophobic_sasa = []
    for row in rows:
        residue = matched.get(row["position"])
        if row["status"] == "no_coordinates":
            continue
        row["observed_atom_sasa_a2"] = float(residue.sasa)
        if row["status"] == "calculated":
            row["sasa_a2"] = float(residue.sasa)
            row["relative_sasa"] = float(residue.sasa) / MAX_ASA[row["residue"]]
        if row["residue"] in HYDROPHOBIC:
            sidechain = SIDECHAIN[row["residue"]].split()
            observed_hydrophobic_sasa.extend(
                atom.sasa for atom in residue if atom.name in sidechain
            )
    count_complete = sum(row["status"] == "calculated" for row in rows)
    complete = count_complete == len(sequence)
    return {
        "chain_id": role,
        "structure_chain_id": chain.id,
        "status": "calculated" if complete else "partial_geometry",
        "sequence_length": len(sequence),
        "residues_with_coordinates": sum(row["status"] != "no_coordinates" for row in rows),
        "residues_with_complete_heavy_atoms": count_complete,
        "alternate_atom_residues": alternate_sites,
        "observed_atom_sasa_a2": fsum(atom.sasa for atom in chain.get_atoms()),
        "observed_hydrophobic_sidechain_sasa_a2": fsum(observed_hydrophobic_sasa),
        "residues": rows,
    }, ion_atoms


def contact_pairs(ion_atoms, *, include_interchain):
    from Bio.PDB import NeighborSearch

    if len(ion_atoms) < 2:
        return []
    identity = {id(atom): key for key, atom in ion_atoms}
    search = NeighborSearch([atom for _, atom in ion_atoms])
    closest = {}
    for left, right in search.search_all(CONTACT_CUTOFF_A, level="A"):
        first, second = sorted((identity[id(left)], identity[id(right)]))
        if first == second or (first[0] != second[0] and not include_interchain):
            continue
        if first[0] == second[0] and second[1] - first[1] <= 1:
            continue
        distance = dist(left.coord, right.coord)
        pair = first, second
        closest[pair] = min(distance, closest.get(pair, distance))
    return [(first, second, distance) for (first, second), distance in sorted(closest.items())]


@lru_cache(maxsize=4)
def geometry(content, fmt, model_index, sequences, mapping, request_assembly):
    from Bio.PDB.Polypeptide import is_aa
    from Bio.PDB.SASA import ShrakeRupley

    model, declared = parse_coordinates(content, fmt, model_index)
    chains = dict(sequences)
    mapped_chains = dict(mapping)
    polymer_chains = set(declared) | {
        chain.id
        for chain in model
        if any(residue.id[0] == " " or is_aa(residue) for residue in chain)
    }
    has_unmapped_chain = bool(polymer_chains - mapped_chains.keys())
    sasa = ShrakeRupley(probe_radius=SASA_PROBE_A, n_points=SASA_POINTS)
    reports, ion_atoms = [], []
    for coordinate_chain, role in mapping:
        if coordinate_chain not in model:
            raise StructureMismatch(f"Structure chain {coordinate_chain!r} was not found")
        chain = model[coordinate_chain]
        matched = mapped_positions(chain, chains[role], declared.get(coordinate_chain), fmt)
        report, atoms = protein_chain_geometry(chain, role, chains[role], matched, sasa)
        reports.append(report)
        ion_atoms.extend(atoms)
    complete_geometry = all(row["status"] == "calculated" for row in reports)
    compute_interface = request_assembly and complete_geometry and not has_unmapped_chain
    interface = None
    if compute_interface:
        for chain in list(model):
            if chain.id not in mapped_chains:
                model.detach_child(chain.id)
        isolated = fsum(row["observed_atom_sasa_a2"] for row in reports)
        sasa.compute(model)
        interface = max(0.0, isolated - fsum(atom.sasa for atom in model.get_atoms()))
    pairs = contact_pairs(ion_atoms, include_interchain=compute_interface)
    return reports, pairs, interface, has_unmapped_chain


def scored_contacts(pairs, chains, mapping, ph, reference_ph, charge_report):
    if ph is None or not pairs:
        return []
    roles = set(mapping.values())
    if charge_report is None:
        from alkali_physchem_charge import charge_by_position

        at_exposure = {role: charge_by_position(chains[role], ph) for role in roles}
        at_reference = {role: charge_by_position(chains[role], reference_ph) for role in roles}
        charges = {
            role: dict(enumerate(zip(at_exposure[role], at_reference[role], strict=True), 1))
            for role in roles
        }
    else:
        if charge_report["ph"] != ph or charge_report["reference_ph"] != reference_ph:
            raise ValueError("Structure contacts require charges at the same pH and reference pH")
        charges = {
            role: {
                site["position"]: (site["charge_e"], site["reference_charge_e"])
                for site in charge_report["chains"][role]["sites"]
                if site["residue"] == chains[role][site["position"] - 1]
            }
            for role in roles
        }
    result = []
    for (left, start), (right, end), distance in pairs:
        lhs, rhs = mapping[left], mapping[right]
        exposure_left, reference_left = charges[lhs][start]
        exposure_right, reference_right = charges[rhs][end]
        product = exposure_left * exposure_right
        original = reference_left * reference_right
        result.append(
            {
                "first": {"chain_id": lhs, "structure_chain_id": left, "position": start},
                "second": {"chain_id": rhs, "structure_chain_id": right, "position": end},
                "min_ionizable_atom_distance_a": distance,
                "sidechain_charge_product_e2": product,
                "reference_sidechain_charge_product_e2": original,
                "delta_sidechain_charge_product_e2": product - original,
            }
        )
    return result


def build_structure_report(chains, copies, options, ph, reference_ph, *, charge_report=None):
    """Return fixed-coordinate descriptors in the input chain's sequence numbering."""
    shape = {
        "status": "not_requested",
        "chains": [],
        "intra_chain_charge_contacts": [],
        "retained_fraction": None,
    }
    assembly = {
        "status": "not_requested",
        "buried_sasa_a2": None,
        "inter_chain_charge_contacts": [],
        "retained_fraction": None,
    }
    output = {"physical_shape": shape, "physical_assembly": assembly}
    if not isinstance(options, dict):
        raise ValueError("physchem.structure requires an object")
    if not options:
        return output
    unknown = options.keys() - {"path", "source", "chain_map", "model_index", "biological_assembly"}
    if unknown:
        raise ValueError(f"Unknown physchem.structure options: {', '.join(sorted(unknown))}")
    path = Path(text_option(options.get("path"), "path"))
    source = text_option(options.get("source"), "source")
    formats = {".pdb": "pdb", ".ent": "pdb", ".cif": "mmcif", ".mmcif": "mmcif"}
    fmt = formats.get(path.suffix.lower())
    if fmt is None:
        raise ValueError("physchem.structure.path requires a PDB or mmCIF file")
    mapping = options.get("chain_map")
    if (
        not isinstance(mapping, dict)
        or not mapping
        or not all(
            isinstance(chain, str) and chain and isinstance(role, str) and role in chains
            for chain, role in mapping.items()
        )
    ):
        raise ValueError("physchem.structure.chain_map must map coordinate chains to query chains")
    model_index = options.get("model_index", 0)
    if type(model_index) is not int or model_index < 0:
        raise ValueError("physchem.structure.model_index must be a nonnegative integer")
    declaration = options.get("biological_assembly")
    assembly_status = "requires_declared_biological_assembly"
    if declaration is not None:
        if not isinstance(declaration, dict):
            raise ValueError("physchem.structure.biological_assembly requires an object")
        assembly["id"] = text_option(declaration.get("id"), "biological_assembly.id")
        assembly["source"] = text_option(declaration.get("source"), "biological_assembly.source")
        if copies.keys() != chains.keys():
            assembly_status = "requires_explicit_stoichiometry"
        elif Counter(mapping.values()) != copies:
            assembly_status = "stoichiometry_mismatch"
        elif sum(copies.values()) == 1:
            assembly_status = "not_applicable_monomer"
        else:
            assembly_status = "assembly_requested"
    content = path.read_bytes()
    output["coordinate_source"] = {
        "source": source,
        "sha256": sha256(content).hexdigest(),
        "format": fmt,
        "model_index": model_index,
        "chain_id_scheme": "label_asym_id" if fmt == "mmcif" else "author",
    }
    try:
        reports, pairs, interface, has_extra_chain = geometry(
            content,
            fmt,
            model_index,
            tuple(sorted(chains.items())),
            tuple(sorted(mapping.items())),
            assembly_status == "assembly_requested",
        )
    except ModuleNotFoundError as exc:
        if exc.name not in {"Bio", "numpy"}:
            raise
        shape["status"] = assembly["status"] = "requires_biopython"
        return output
    except StructureMismatch as exc:
        shape["status"] = assembly["status"] = "structure_mapping_unavailable"
        output["reason"] = str(exc)
        return output
    contacts = scored_contacts(pairs, chains, mapping, ph, reference_ph, charge_report)
    missing_query_chains = sorted(set(chains) - set(mapping.values()))
    complete = not missing_query_chains and all(row["status"] == "calculated" for row in reports)
    shape.update(
        {
            "status": "calculated" if complete else "partial_geometry",
            "chains": deepcopy(reports),
            "unmapped_query_chains": missing_query_chains,
            "intra_chain_charge_contacts": [
                row
                for row in contacts
                if row["first"]["structure_chain_id"] == row["second"]["structure_chain_id"]
            ],
        }
    )
    if assembly_status == "assembly_requested":
        if has_extra_chain:
            assembly_status = "unmapped_assembly_chain"
        else:
            assembly_status = (
                "calculated" if interface is not None else "requires_complete_assembly_geometry"
            )
    assembly.update(
        {
            "status": assembly_status,
            "buried_sasa_a2": interface,
            "inter_chain_charge_contacts": [
                row
                for row in contacts
                if row["first"]["structure_chain_id"] != row["second"]["structure_chain_id"]
            ],
        }
    )
    output["methods"] = {
        "scope": "static_protein_coordinates",
        "sasa": {
            "probe_radius_a": SASA_PROBE_A,
            "points_per_atom": SASA_POINTS,
            "source": "https://doi.org/10.1016/0022-2836(73)90011-9",
        },
        "relative_sasa": (
            "Isolated-chain residue SASA divided by the Tien et al. theoretical maximum."
        ),
        "relative_sasa_source": "https://doi.org/10.1371/journal.pone.0080635",
        "hydrophobic_sidechains": "".join(sorted(HYDROPHOBIC)),
        "excluded_coordinates": "Water, ligands, hydrogens and unoccupied atoms are omitted.",
        "partial_geometry": (
            "Areas describe observed atoms. Missing neighboring atoms can inflate exposure."
        ),
        "alternate_atoms": (
            "One alternate per residue is used with shared atoms. Selection prioritizes "
            "heavy-atom coverage, then mean occupancy, then label."
        ),
        "contacts": {
            "cutoff_a": CONTACT_CUTOFF_A,
            "pka_basis": "query_charge_report"
            if charge_report
            else "default_sequence_sidechain_pka",
            "reference_ph": reference_ph,
            "exposure_ph": ph,
            "pair_scope": "Nonadjacent residues within a chain and pairs across assembly chains.",
            "chemistry_scope": (
                "Charge products assume free thiols unless the query charge model overrides them. "
                "They omit dielectric screening and are not interaction energies."
            ),
        },
        "buried_sasa": (
            "Sum of isolated-chain SASA minus the declared assembly SASA, across all chain sides."
        ),
    }
    return output
