"""Slow an Asn down by the helix and hydrogen-bond observations Robinson published.

The pentapeptide half-life is a free-peptide rate. In a folded chain an Asn inside a
helix, or one whose side chain and successor backbone nitrogen are hydrogen bonded,
deamidates far more slowly. Robinson's observations S1, S2, S3, S6, S7 and S8 state
exactly that, and their coefficients are already in the published model file.

Only the observations that can be read off coordinates are used. S4, S5, S9, S10, S11
and S12 need a judgement this module cannot make, so they stay unset. Leaving them out
adds nothing; filling them with zero would invent retardation, because the published
S10 to S12 terms are written as a shortfall from a constant.

Nothing here is fitted. The coefficients, the 0.48 factor and the 3.3 angstrom bond
length are published values. The donor angle gate and the mutation rule below are this
repository's operationalization and are labelled as such.
"""

import math

from alkali_deamidation_coefficient import (
    load_model,
    observation_definitions,
    partial_exponent_sum,
)
from alkali_physchem_structure import HYDROPHOBIC, MAX_ASA, SASA_POINTS, SASA_PROBE_A

# "accepted if the bond length was 3.3 A or less", Robinson 2001b Materials and Methods.
HYDROGEN_BOND_MAX_A = 3.3
# Operationalizes "there was room in the structure to accommodate the van der Waals
# radius of the hydrogen". Only applied when the model carries explicit hydrogens.
MIN_DONOR_ANGLE_DEG = 90.0
COVALENT_HYDROGEN_MAX_A = 1.3
BACKBONE_ATOMS = frozenset({"N", "CA", "C", "O", "OXT"})
# Heavy atoms that donate a hydrogen bond when a hydrogen is attached, and the atoms
# that can accept one. Used when a deposited model carries no hydrogens.
DONOR_ATOMS = frozenset(
    {"N", "ND1", "ND2", "NE", "NE1", "NE2", "NH1", "NH2", "NZ", "OG", "OG1", "OH", "SG"}
)
ACCEPTOR_ATOMS = frozenset(
    {"O", "OXT", "OD1", "OD2", "OE1", "OE2", "OG", "OG1", "OH", "ND1", "NE2", "SD"}
)
ASN_CARBONYL_OXYGEN = "OD1"
ASN_AMIDE_NITROGEN = "ND2"
HELIX_TURN_STEP = 4
HELIX_END_RANGE = 3
# Chothia's hydrophobic burial energy, about 25 cal per mole per square angstrom of
# buried surface. Declared before any comparison and never fitted to a capacity curve.
# https://doi.org/10.1038/248338a0
BURIAL_KCAL_PER_A2 = 0.025
GAS_CONSTANT_KCAL = 0.00198720425864083
# Robinson's half-lives are 37 C, so the published exponent is in units of RT there.
TEMPERATURE_K = 310.15


def _standard_residues(chain):
    """Map residue sequence numbers to residues.

    An insertion code or a repeated number is not a sequence index, so it is rejected
    instead of being paired with the wrong letter.
    """
    residues = {}
    for residue in chain:
        if residue.id[0] != " ":
            continue
        number, insertion = residue.id[1], residue.id[2]
        if insertion != " ":
            raise ValueError(f"Residue {number} has insertion code {insertion!r}")
        if number in residues:
            raise ValueError(f"Residue number {number} is repeated")
        residues[number] = residue
    return residues


def _angle_degrees(first, vertex, second):
    left = [first.coord[axis] - vertex.coord[axis] for axis in range(3)]
    right = [second.coord[axis] - vertex.coord[axis] for axis in range(3)]
    lengths = [math.sqrt(sum(value * value for value in side)) for side in (left, right)]
    if any(length == 0 for length in lengths):
        return None
    cosine = sum(a * b for a, b in zip(left, right, strict=True)) / (lengths[0] * lengths[1])
    return math.degrees(math.acos(min(1.0, max(-1.0, cosine))))


def _attached_hydrogens(residue, atom):
    return [
        other
        for other in residue
        if other.element == "H" and (other - atom) <= COVALENT_HYDROGEN_MAX_A
    ]


def _accepts_geometry(donor_residue, donor_atom, acceptor_atom):
    """Return the donor angle, or None when the published distance rule is enough."""
    hydrogens = _attached_hydrogens(donor_residue, donor_atom)
    if not hydrogens:
        return None, True
    angles = [
        angle
        for angle in (_angle_degrees(donor_atom, hydrogen, acceptor_atom) for hydrogen in hydrogens)
        if angle is not None
    ]
    if not angles:
        return None, True
    best = max(angles)
    return best, best >= MIN_DONOR_ANGLE_DEG


def hydrogen_bonds(chain):
    """List hydrogen bonds under the published length rule.

    A bond is reported once, from the donor heavy atom to the acceptor heavy atom.
    A residue is never paired with itself, because the resulting five-membered
    pseudo-rings are not hydrogen bonds under the customary viewer criteria. Backbone
    atoms of adjacent residues are not paired either, so a peptide bond is not counted.
    A side chain and a neighbouring backbone can bond, including the successor
    nitrogen donating to the Asn side-chain carbonyl that Robinson counts in S6.
    """
    residues = _standard_residues(chain)
    carries_hydrogens = any(
        atom.element == "H" for residue in residues.values() for atom in residue
    )
    bonds = []
    for donor_position, donor_residue in residues.items():
        for donor_atom in donor_residue:
            if donor_atom.get_name() not in DONOR_ATOMS:
                continue
            if carries_hydrogens and not _attached_hydrogens(donor_residue, donor_atom):
                continue
            donor_backbone = donor_atom.get_name() in BACKBONE_ATOMS
            for acceptor_position, acceptor_residue in residues.items():
                gap = abs(acceptor_position - donor_position)
                for acceptor_atom in acceptor_residue:
                    if acceptor_atom.get_name() not in ACCEPTOR_ATOMS:
                        continue
                    acceptor_backbone = acceptor_atom.get_name() in BACKBONE_ATOMS
                    if gap == 0:
                        continue
                    if donor_backbone and acceptor_backbone and gap == 1:
                        continue
                    distance = donor_atom - acceptor_atom
                    if distance > HYDROGEN_BOND_MAX_A:
                        continue
                    angle, accepted = _accepts_geometry(donor_residue, donor_atom, acceptor_atom)
                    if not accepted:
                        continue
                    bonds.append(
                        {
                            "donor_position": donor_position,
                            "donor_atom": donor_atom.get_name(),
                            "donor_sidechain": donor_atom.get_name() not in BACKBONE_ATOMS,
                            "acceptor_position": acceptor_position,
                            "acceptor_atom": acceptor_atom.get_name(),
                            "acceptor_sidechain": acceptor_atom.get_name() not in BACKBONE_ATOMS,
                            "distance_a": float(distance),
                            "donor_angle_deg": angle,
                        }
                    )
    return bonds


def helix_segments(chain):
    """Return inclusive helix spans from repeated backbone i to i+4 hydrogen bonds.

    Robinson took helices from the Swiss PDB viewer's customary criteria. The customary
    criterion for an alpha helix is the i to i+4 backbone bond, and a helix needs two
    consecutive turns, so a single isolated turn does not open a segment.
    """
    residues = _standard_residues(chain)
    turns = set()
    for position, residue in residues.items():
        successor = residues.get(position + HELIX_TURN_STEP)
        if successor is None or "O" not in residue or "N" not in successor:
            continue
        if (successor["N"] - residue["O"]) > HYDROGEN_BOND_MAX_A:
            continue
        _, accepted = _accepts_geometry(successor, successor["N"], residue["O"])
        if accepted:
            turns.add(position)
    helical = set()
    for position in turns:
        if position + 1 in turns:
            helical.update(range(position + 1, position + HELIX_TURN_STEP + 1))
    segments = []
    for position in sorted(helical):
        if segments and position == segments[-1][1] + 1:
            segments[-1] = (segments[-1][0], position)
        else:
            segments.append((position, position))
    return segments


def helix_observations(position, segments):
    """Return S1, S2 or S3 for one position under the transcribed definitions."""
    for start, end in segments:
        if not start <= position <= end:
            continue
        from_amino = position - start + 1
        from_carboxyl = end - position + 1
        if from_amino <= HELIX_END_RANGE and from_amino <= from_carboxyl:
            return {"S1": from_amino}
        if from_carboxyl <= HELIX_END_RANGE:
            return {"S2": from_carboxyl}
        return {"S3": 1}
    return {}


def _partner(bond, other, sidechain):
    return {
        "position": other,
        "sidechain": sidechain,
        "distance_a": bond["distance_a"],
        "identity": (
            bond["donor_position"],
            bond["donor_atom"],
            bond["acceptor_position"],
            bond["acceptor_atom"],
        ),
    }


def asparagine_bond_observations(position, bonds, *, successor_position):
    """Count S6, S7 and S8 for one Asn and name the residue on the other end.

    A bond that qualifies as S6 or S7 is left out of S8, including one past the published
    maximum, so the same interaction is never entered twice. When more bonds qualify
    than that maximum, the shortest ones are kept.
    """
    counted = {"S6": [], "S7": [], "S8": []}
    for bond in bonds:
        donor = (bond["donor_position"], bond["donor_atom"])
        acceptor = (bond["acceptor_position"], bond["acceptor_atom"])
        if acceptor == (position, ASN_CARBONYL_OXYGEN):
            name, other, sidechain = "S6", bond["donor_position"], bond["donor_sidechain"]
        elif donor == (position, ASN_AMIDE_NITROGEN):
            name, other, sidechain = "S7", bond["acceptor_position"], bond["acceptor_sidechain"]
        elif acceptor == (position, ASN_AMIDE_NITROGEN):
            name, other, sidechain = "S7", bond["donor_position"], bond["donor_sidechain"]
        elif donor == (successor_position, "N"):
            name, other, sidechain = "S8", bond["acceptor_position"], bond["acceptor_sidechain"]
        else:
            continue
        counted[name].append(_partner(bond, other, sidechain))
    sidechain_bonds = {row["identity"] for name in ("S6", "S7") for row in counted[name]}
    counted["S8"] = [row for row in counted["S8"] if row["identity"] not in sidechain_bonds]
    limits = {"S6": 2, "S7": 2, "S8": 1}
    return {
        name: [
            {"position": row["position"], "sidechain": row["sidechain"]}
            for row in sorted(rows, key=lambda row: row["distance_a"])[: limits[name]]
        ]
        for name, rows in counted.items()
        if rows
    }


def retardation_exponent(observations):
    """Return 0.48 x sum, the published addition to the activation energy in RT units."""
    if not observations:
        return 0.0
    exponent = load_model()["structure_proportionality_factor"] * partial_exponent_sum(observations)
    if exponent < 0:
        raise ValueError("Helix and hydrogen-bond observations cannot speed an Asn up")
    return exponent


def retardation_factor(observations, *, erosion_rt=0.0):
    """Return exp(0.48 x sum), less any folding energy the chain no longer has.

    Robinson states that each structural factor is added to the reaction activation
    energy, so the exponent is already in units of RT. A substitution that unpicks the
    fold removes some of that energy. The result is floored at the unprotected rate,
    because losing the fold cannot make an Asn slower than a free pentapeptide.
    """
    if erosion_rt < 0:
        raise ValueError("Erosion must be a loss of folding energy, not a gain")
    return math.exp(max(0.0, retardation_exponent(observations) - erosion_rt))


def burial_fractions(chain, sequence):
    """Return the buried fraction of each residue, from Shrake-Rupley on the chain.

    Hydrogens are dropped from a copy first, because the Tien maxima are heavy-atom
    areas and an NMR model's explicit hydrogens would otherwise shrink every value.
    """
    from Bio.PDB.SASA import ShrakeRupley

    heavy = chain.copy()
    for residue in heavy:
        for atom in [atom for atom in residue if atom.element == "H"]:
            residue.detach_child(atom.get_id())
    ShrakeRupley(probe_radius=SASA_PROBE_A, n_points=SASA_POINTS).compute(heavy, level="R")
    buried = {}
    for position, residue in _standard_residues(heavy).items():
        index = position - 1
        if not 0 <= index < len(sequence):
            continue
        maximum = MAX_ASA.get(sequence[index])
        if not maximum:
            continue
        buried[position] = max(0.0, 1.0 - float(residue.sasa) / maximum)
    return buried


def destabilization_rt(substitutions, sequence, buried):
    """Return the folding energy a set of substitutions removes, in units of RT.

    Only the surface a smaller hydrophobic side chain stops burying is counted,
    priced with Chothia's published burial energy. Asparagine and the other polar
    residues are not in that set, so replacing one of them is not treated as unpicking
    the core. A substitution to a larger residue, or one at a fully exposed position,
    costs nothing here either. This says nothing about packing strain or about any new
    bond the replacement might make.
    """
    lost = 0.0
    for position, replacement in sorted(substitutions.items()):
        index = position - 1
        if not 0 <= index < len(sequence):
            raise ValueError(f"Position {position} is outside the chain")
        if sequence[index] not in HYDROPHOBIC:
            continue
        native = MAX_ASA.get(sequence[index])
        incoming = MAX_ASA.get(replacement)
        if native is None or incoming is None:
            raise ValueError(f"Position {position} names a residue outside the Tien scale")
        shrinkage = max(0.0, native - incoming)
        lost += buried.get(position, 0.0) * shrinkage * BURIAL_KCAL_PER_A2
    return lost / (GAS_CONSTANT_KCAL * TEMPERATURE_K)


def successor_donor_bonds(position, bonds):
    """Return every hydrogen bond donated by the backbone NH after this residue.

    The acceleration gate cares whether that nitrogen is already occupied. A bond that
    Robinson counts as S6 or S7, and a bond dropped by the S8 cap, still occupies it.
    """
    return [
        {"position": bond["acceptor_position"], "sidechain": bond["acceptor_sidechain"]}
        for bond in bonds
        if bond["donor_position"] == position + 1 and bond["donor_atom"] == "N"
    ]


def chain_protection(chain, sequence):
    """Return the protection evidence for every Asn of one chain.

    Each entry holds the observations, the residues on the other end of each counted
    bond, and the retardation factor that multiplies the pentapeptide half-life.
    """
    residues = _standard_residues(chain)
    segments = helix_segments(chain)
    bonds = hydrogen_bonds(chain)
    protection = {}
    for position, residue in sorted(residues.items()):
        index = position - 1
        in_sequence = 0 <= index < len(sequence)
        letter = sequence[index] if in_sequence else ""
        if residue.get_resname() == "ASN" and letter != "N":
            raise ValueError(f"Asn at residue {position} does not match the sequence")
        if letter == "N" and residue.get_resname() != "ASN":
            raise ValueError(
                f"Sequence position {position} is Asn but the coordinates are "
                f"{residue.get_resname()}"
            )
        if letter != "N":
            continue
        partners = asparagine_bond_observations(position, bonds, successor_position=position + 1)
        observations = {**helix_observations(position, segments)}
        observations.update({name: len(rows) for name, rows in partners.items()})
        occupied = successor_donor_bonds(position, bonds)
        protection[position] = {
            "observations": observations,
            "partners": partners,
            "successor_bonds": occupied,
            "retardation_factor": retardation_factor(observations),
            "successor_nitrogen_bonded": bool(occupied),
        }
    return protection


def mutant_protection(protection, substituted, *, erosion_rt=0.0):
    """Recompute protection after substituting one or more side chains away.

    A substituted residue no longer offers its side-chain hydrogen bonds, so every
    observation that leaned on one is dropped and the partner Asn speeds back up.
    Backbone bonds and the helix assignment survive, because a substitution to another
    standard residue keeps the backbone. A replacement that could donate some different
    hydrogen bond is still counted as a loss; there are no mutant coordinates here.

    `erosion_rt` is the folding energy the same substitutions removed. It is taken off
    every remaining site, so unpicking the core speeds up the Asn that the core was
    holding still, and leaves an already unprotected Asn where it was.
    """
    substituted = set(substituted)
    updated = {}
    for position, entry in protection.items():
        if position in substituted:
            continue
        partners = {
            name: [row for row in rows if not (row["sidechain"] and row["position"] in substituted)]
            for name, rows in entry["partners"].items()
        }
        partners = {name: rows for name, rows in partners.items() if rows}
        observations = {
            name: value
            for name, value in entry["observations"].items()
            if name not in {"S6", "S7", "S8"}
        }
        observations.update({name: len(rows) for name, rows in partners.items()})
        occupied = [
            row
            for row in entry.get("successor_bonds", ())
            if not (row["sidechain"] and row["position"] in substituted)
        ]
        updated[position] = {
            "observations": observations,
            "partners": partners,
            "successor_bonds": occupied,
            "retardation_factor": retardation_factor(observations, erosion_rt=erosion_rt),
            "successor_nitrogen_bonded": bool(occupied),
        }
    return updated


def describe():
    """Return the transcribed wording for the observations this module computes."""
    definitions = observation_definitions()
    return {
        name: definitions[name]["text"]
        for name in sorted(definitions)
        if definitions[name]["computable_from_coordinates"]
    }
