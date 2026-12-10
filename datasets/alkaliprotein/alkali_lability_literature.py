"""Compare the protein alkali-lability score with published alkali conclusions.

The protein score is the length-normalized sum of residue scores. A published pair
is counted as correct when the more alkali-tolerant sequence receives the lower
score. Variants the same length as the Z domain are scored on the 2SPZ coordinates:
helix and hydrogen-bond retardation stay, a substituted side chain drops the bonds
it donated, and a smaller buried side chain spends Chothia's burial energy. There
are no mutant coordinates, and none of those terms is fitted to the capacity data.

Zvar sequences are the monomers printed in US 10,501,557. The parental Zvar
sequence is not printed as its own SEQ ID in that text extract; it is rebuilt by
reversing the named N11E substitution in SEQ ID NO 13, then checked by replaying
every other named substitution onto that parent.
"""

import copy
import math
from functools import lru_cache
from pathlib import Path

from alkali_lability_score import geometry_from_chain, protein_lability, score_chain
from alkali_structure_protection import (
    burial_fractions,
    chain_protection,
    destabilization_rt,
    mutant_protection,
)

# Model 0 of 2SPZ chain A. The full NMR file under outputs/ is gitignored, so the
# comparison reads this deposited copy and does not depend on a local download.
Z_STRUCTURE = Path(__file__).resolve().parent / "validation" / "2spz_model0.pdb"

B_DOMAIN = "ADNKFNKEQQNAFYEILHLPNLNEEQRNGFIQSLKDDPSQSANLLAEAKKLNDAQAPK"
Z_DOMAIN = "VDNKFNKEQQNAFYEILHLPNLNEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK"
# US 10,501,557 SEQ ID NO 13 with Asn restored at position 11.
ZVAR = "VDAKFDKEQQNAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK"

# Monomers copied from US 10,501,557. Spaces in the patent text are removed.
PATENT_MONOMERS = {
    "Zvar(Q9A, N11E, N43A)": "VDAKFDKEAQEAFYEILHLPNLTEEQRNAFIQSLKDDPSQSAALLAEAKKLNDAQAPK",
    "Zvar(Q9A, N11E, N28A, N43A)": "VDAKFDKEAQEAFYEILHLPNLTEEQRAAFIQSLKDDPSQSAALLAEAKKLNDAQAPK",
    "Zvar(Q9A, N11E, Q40V, A42K, N43E, L44I)": (
        "VDAKFDKEAQEAFYEILHLPNLTEEQRNAFIQSLKDDPSVSKEILAEAKKLNDAQAPK"
    ),
    "Zvar(Q9A, N11E, Q40V, A42K, N43A, L44I)": (
        "VDAKFDKEAQEAFYEILHLPNLTEEQRNAFIQSLKDDPSVSKAILAEAKKLNDAQAPK"
    ),
    "Zvar(N11E, Q32A)": "VDAKFDKEQQEAFYEILHLPNLTEEQRNAFIASLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11E)": "VDAKFDKEQQEAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11E, Q32E, Q40E)": "VDAKFDKEQQEAFYEILHLPNLTEEQRNAFIESLKDDPSESANLLAEAKKLNDAQAPK",
    "Zvar(N11E, Q32E, K50R)": "VDAKFDKEQQEAFYEILHLPNLTEEQRNAFIESLKDDPSQSANLLAEAKRLNDAQAPK",
    "Zvar(N11K)": "VDAKFDKEQQKAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11K, H18K, S33K, D37E, A42R, N43A, L44I, K50R, L51Y)": (
        "VDAKFDKEQQKAFYEILKLPNLTEEQRNAFIQKLKDEPSQSRAILAEAKRYNDAQAPK"
    ),
    "Zvar(Q9A, N11E, N28A, Q40V, A42K, N43A, L44I)": (
        "VDAKFDKEAQEAFYEILHLPNLTEEQRAAFIQSLKDDPSVSKAILAEAKKLNDAQAPK"
    ),
    # The printed sequence also replaces Asn28. The SEQ ID title omits that substitution.
    "Zvar(Q9A, N11K, H18K, S33K, D37E, A42R, N43A, L44I, K50R, L51Y)": (
        "VDAKFDKEAQKAFYEILKLPNLTEEQRAAFIQKLKDEPSQSRAILAEAKRYNDAQAPK"
    ),
    "Zvar(N11K, H18K, D37E, A42R, N43A, L44I)": (
        "VDAKFDKEQQKAFYEILKLPNLTEEQRNAFIQSLKDEPSQSRAILAEAKKLNDAQAPK"
    ),
    "Zvar(Q9A, N11K, H18K, D37E, A42R, N43A, L44I)": (
        "VDAKFDKEAQKAFYEILKLPNLTEEQRNAFIQSLKDEPSQSRAILAEAKKLNDAQAPK"
    ),
    "Zvar(Q9A, N11K, H18K, D37E, A42R, N43A, L44I, K50R)": (
        "VDAKFDKEAQKAFYEILKLPNLTEEQRNAFIQSLKDEPSQSRAILAEAKRLNDAQAPK"
    ),
    "Zvar(Q9A, N11K, H18K, D37E, A42R)": (
        "VDAKFDKEAQKAFYEILKLPNLTEEQRNAFIQSLKDEPSQSRNLLAEAKKLNDAQAPK"
    ),
    "Zvar(N11Y)": "VDAKFDKEQQYAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11T)": "VDAKFDKEQQTAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11F)": "VDAKFDKEQQFAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11L)": "VDAKFDKEQQLAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11W)": "VDAKFDKEQQWAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11I)": "VDAKFDKEQQIAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11M)": "VDAKFDKEQQMAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11V)": "VDAKFDKEQQVAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11A)": "VDAKFDKEQQAAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11H)": "VDAKFDKEQQHAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(N11R)": "VDAKFDKEQQRAFYEILHLPNLTEEQRNAFIQSLKDDPSQSANLLAEAKKLNDAQAPK",
    "Zvar(Q9A, N11E, D37E, Q40V, A42K, N43A, L44I)": (
        "VDAKFDKEAQEAFYEILHLPNLTEEQRNAFIQSLKDEPSVSKAILAEAKKLNDAQAPK"
    ),
    "Zvar(Q9A, N11E, D37E, Q40V, A42R, N43A, L44I)": (
        "VDAKFDKEAQEAFYEILHLPNLTEEQRNAFIQSLKDEPSVSRAILAEAKKLNDAQAPK"
    ),
}

# Remaining IgG capacity of the homotetramer after 100 cycles of 10 min in
# 0.5 M NaOH, US 10,501,557 Table 2. The hexamer is omitted: it uses a monomer
# already listed, and a repeated sequence has the same length-normalized score.
TABLE2_REMAINING_PERCENT = {
    (): 67,
    ("Q9A", "N11E", "N43A"): 81,
    ("Q9A", "N11E", "N28A", "N43A"): 80,
    ("Q9A", "N11E", "Q40V", "A42K", "N43E", "L44I"): 84,
    ("Q9A", "N11E", "Q40V", "A42K", "N43A", "L44I"): 90,
    ("Q9A", "N11E", "N28A", "Q40V", "A42K", "N43A", "L44I"): 84,
}


def mutation_tokens(specification):
    """Split a patent mutation list such as 'N11E, Q32A'."""
    return [token.strip() for token in specification.split(",") if token.strip()]


def apply_mutations(sequence, tokens):
    """Apply substitutions written as original, position, replacement."""
    chars = list(sequence)
    for token in tokens:
        if len(token) < 3 or not token[1:-1].isdigit():
            raise ValueError(f"Unreadable mutation {token}")
        position = int(token[1:-1])
        if chars[position - 1] != token[0]:
            raise ValueError(f"{token} does not match {chars[position - 1]} at {position}")
        chars[position - 1] = token[-1]
    return "".join(chars)


def mutation_key(name):
    """Return the substitution tuple inside a Zvar(...) name."""
    return tuple(mutation_tokens(name[name.index("(") + 1 : -1]))


def sequence_score(sequence):
    """Protein alkali-lability score from residue sequence scores only."""
    return protein_lability(score_chain(sequence))


def substitutions_from(parent, variant):
    """Return {position: replacement} for two equal-length sequences."""
    if len(parent) != len(variant):
        raise ValueError("Variant must keep the parent length to share its coordinates")
    return {
        index + 1: residue
        for index, (old, residue) in enumerate(zip(parent, variant, strict=True))
        if old != residue
    }


def read_chain(path, chain_id="A"):
    """Read one chain from a PDB or mmCIF file."""
    from Bio.PDB import MMCIFParser, PDBParser

    path = Path(path)
    if path.suffix.lower() in {".cif", ".mmcif"}:
        parser = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False)
    elif path.suffix.lower() == ".pdb":
        parser = PDBParser(QUIET=True)
    else:
        raise ValueError(f"Unsupported structure format: {path.suffix}")
    return parser.get_structure(path.stem, str(path))[0][chain_id]


@lru_cache(maxsize=1)
def _cached_z_context(path, chain_id):
    chain = read_chain(path, chain_id)
    return {
        "protection": chain_protection(chain, Z_DOMAIN),
        "burial": burial_fractions(chain, Z_DOMAIN),
        "attack": geometry_from_chain(chain, Z_DOMAIN),
    }


def z_context(path=Z_STRUCTURE, chain_id="A"):
    """Read the Z-domain parent once: protection, burial and attack geometry.

    Callers receive a copy. The cached object stays untouched when a variant drops
    partners or rewrites a geometry row.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Z-domain coordinates are not available at {path}")
    return copy.deepcopy(_cached_z_context(str(path), chain_id))


def variant_geometry(sequence, context):
    """Carry parent geometry onto a variant, then drop what the substitutions remove."""
    substituted = substitutions_from(Z_DOMAIN, sequence)
    erosion = destabilization_rt(substituted, Z_DOMAIN, context["burial"])
    protected = mutant_protection(context["protection"], set(substituted), erosion_rt=erosion)
    geometry = {}
    for position, observed in context["attack"].items():
        if position not in substituted:
            geometry[position] = dict(observed)
    for position, entry in protected.items():
        row = geometry.setdefault(position, {})
        row["retardation_factor"] = entry["retardation_factor"]
        row["successor_nitrogen_bonded"] = entry["successor_nitrogen_bonded"]
    return geometry


def protected_score(sequence, context=None):
    """Protein score after helix, hydrogen-bond and burial terms from 2SPZ."""
    if len(sequence) != len(Z_DOMAIN):
        raise ValueError("Protection from 2SPZ only covers a chain of the same length")
    context = z_context() if context is None else context
    scored = score_chain(sequence, variant_geometry(sequence, context))
    return protein_lability(scored, field="structure_score")


def _pair(source, more_tolerant, less_tolerant, more_sequence, less_sequence, evidence):
    more = protected_score(more_sequence)
    less = protected_score(less_sequence)
    return {
        "source": source,
        "more_tolerant": more_tolerant,
        "less_tolerant": less_tolerant,
        "more_score": more["protein_score"],
        "less_score": less["protein_score"],
        "correct": more["protein_score"] < less["protein_score"],
        "evidence": evidence,
    }


def linhult_sequences():
    """Z-domain variants named by Linhult et al. 2004, built on the 2SPZ sequence."""
    variants = {
        "Z": (),
        "Z(N23T)": ("N23T",),
        "Z(F30A)": ("F30A",),
        "Z(F30A,N6A)": ("F30A", "N6A"),
        "Z(F30A,N11S)": ("F30A", "N11S"),
        "Z(F30A,N21A)": ("F30A", "N21A"),
        "Z(F30A,N23T)": ("F30A", "N23T"),
        "Z(F30A,N28A)": ("F30A", "N28A"),
        "Z(F30A,N43E)": ("F30A", "N43E"),
        "Z(F30A,N52A)": ("F30A", "N52A"),
    }
    return {name: apply_mutations(Z_DOMAIN, tokens) for name, tokens in variants.items()}


def directional_pairs():
    """Published inequalities. Correct means the more tolerant sequence scores lower."""
    linhult = linhult_sequences()
    alkali = "0.5 M NaOH column CIP"
    pairs = [
        _pair(
            "B 结构域与 Z",
            "Z",
            "B",
            Z_DOMAIN,
            B_DOMAIN,
            "Z 相对 B 为 A1V、G29A，去掉了 Asn–Gly。",
        ),
        _pair(
            "Linhult 2004",
            "Z(N23T)",
            "Z",
            linhult["Z(N23T)"],
            linhult["Z"],
            f"同一 {alkali} 下，Z(N23T) 比 Z 更耐碱；累计暴露约 23 h。",
        ),
        _pair(
            "Linhult 2004",
            "Z(F30A,N23T)",
            "Z(F30A)",
            linhult["Z(F30A,N23T)"],
            linhult["Z(F30A)"],
            "7.5 h 累计暴露后，容量损失 28%，对照 Z(F30A) 为 70%。",
        ),
        _pair(
            "Linhult 2004",
            "Z(F30A,N28A)",
            "Z(F30A)",
            linhult["Z(F30A,N28A)"],
            linhult["Z(F30A)"],
            "N28A 提高了 Z(F30A) 的耐碱能力。",
        ),
        _pair(
            "Linhult 2004",
            "Z(F30A)",
            "Z(F30A,N21A)",
            linhult["Z(F30A)"],
            linhult["Z(F30A,N21A)"],
            "N21A 破坏 N21 与 N52 的氢键，碱清洗后容量进一步下降。",
        ),
        _pair(
            "Linhult 2004",
            "Z",
            "Z(F30A)",
            linhult["Z"],
            linhult["Z(F30A)"],
            "F30A 使核心稳定性下降约 3.5 kcal/mol，Z(F30A) 不如 Z 耐碱。",
        ),
    ]
    parent = protected_score(ZVAR)
    for name, sequence in PATENT_MONOMERS.items():
        score = protected_score(sequence)
        pairs.append(
            {
                "source": "US 10,501,557",
                "more_tolerant": name,
                "less_tolerant": "Zvar",
                "more_score": score["protein_score"],
                "less_score": parent["protein_score"],
                "correct": score["protein_score"] < parent["protein_score"],
                "evidence": "专利称这些替换相对 Zvar 提高了碱洗后的 IgG 容量保留。",
            }
        )
    return pairs


def null_pairs():
    """Substitutions Linhult reported as unimportant for alkaline capacity."""
    linhult = linhult_sequences()
    reference = protected_score(linhult["Z(F30A)"])["protein_score"]
    rows = []
    for name in ("Z(F30A,N6A)", "Z(F30A,N11S)", "Z(F30A,N43E)", "Z(F30A,N52A)"):
        score = protected_score(linhult[name])["protein_score"]
        rows.append(
            {
                "variant": name,
                "reference": "Z(F30A)",
                "variant_score": score,
                "reference_score": reference,
                "correct": math.isclose(score, reference),
                "evidence": "Linhult 等写明该位点替换对碱清洗容量没有重要作用。",
            }
        )
    return rows


def table2_rank():
    """Spearman correlation between protein score and Table 2 remaining capacity."""
    points = [
        {
            "name": "Zvar",
            "remaining_percent": TABLE2_REMAINING_PERCENT[()],
            **protected_score(ZVAR),
        }
    ]
    for name in PATENT_MONOMERS:
        key = mutation_key(name)
        if key not in TABLE2_REMAINING_PERCENT:
            continue
        points.append(
            {
                "name": name,
                "remaining_percent": TABLE2_REMAINING_PERCENT[key],
                **protected_score(PATENT_MONOMERS[name]),
            }
        )
    coefficient = _spearman(
        [row["protein_score"] for row in points],
        [row["remaining_percent"] for row in points],
    )
    return {"points": points, "spearman": coefficient}


def capacity_order(points):
    """Pairwise order of sequences whose published remaining capacities differ."""
    rows = []
    for index, left in enumerate(points):
        for right in points[index + 1 :]:
            if left["remaining_percent"] == right["remaining_percent"]:
                continue
            higher, lower = (
                (left, right)
                if left["remaining_percent"] > right["remaining_percent"]
                else (right, left)
            )
            rows.append(
                {
                    "source": "US 10,501,557 Table 2",
                    "more_tolerant": higher["name"],
                    "less_tolerant": lower["name"],
                    "more_score": higher["protein_score"],
                    "less_score": lower["protein_score"],
                    "correct": higher["protein_score"] < lower["protein_score"],
                    "evidence": (
                        f"100 次 0.5 M NaOH 后剩余容量 "
                        f"{higher['remaining_percent']:.0f}% 对 {lower['remaining_percent']:.0f}%。"
                    ),
                }
            )
    return rows


def accuracy(rows):
    """Return correct count, total, and the rows that missed the published order."""
    misses = [row for row in rows if not row["correct"]]
    return {"correct": len(rows) - len(misses), "total": len(rows), "misses": misses}


def _ranks(values):
    order = sorted(range(len(values)), key=lambda index: values[index])
    ranks = [0.0] * len(values)
    start = 0
    while start < len(values):
        stop = start
        while stop + 1 < len(values) and values[order[stop + 1]] == values[order[start]]:
            stop += 1
        rank = (start + stop) / 2 + 1
        for index in range(start, stop + 1):
            ranks[order[index]] = rank
        start = stop + 1
    return ranks


def _spearman(left, right):
    if len(left) != len(right) or len(left) < 2:
        raise ValueError("Spearman correlation needs at least two paired values")
    left_ranks = _ranks(left)
    right_ranks = _ranks(right)
    left_mean = math.fsum(left_ranks) / len(left_ranks)
    right_mean = math.fsum(right_ranks) / len(right_ranks)
    numerator = math.fsum(
        (a - left_mean) * (b - right_mean) for a, b in zip(left_ranks, right_ranks, strict=True)
    )
    left_scale = math.sqrt(math.fsum((value - left_mean) ** 2 for value in left_ranks))
    right_scale = math.sqrt(math.fsum((value - right_mean) ** 2 for value in right_ranks))
    if left_scale == 0 or right_scale == 0:
        return 0.0
    return numerator / (left_scale * right_scale)
