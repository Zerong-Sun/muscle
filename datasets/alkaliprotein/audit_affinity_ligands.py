#!/usr/bin/env python3
"""Score the common affinity ligands and their published mutations under alkali.

Each ligand family is scored twice: once from sequence alone, so families can be
compared, and once with the deposited coordinates of that family's parent, so the
helix and hydrogen-bond protection terms apply. Published mutants are built on the
parent sequence and carry the parent geometry, exactly as the Z-domain comparison in
alkali_lability_literature does.

Nothing is fitted. Where a source reports remaining binding capacity, the score is
compared to it by rank only. Ligands whose sequence the vendor has not disclosed are
listed as not scorable rather than guessed at.
"""

import argparse
import copy
import csv
import json
import math
import urllib.request
from collections import defaultdict
from functools import cache
from pathlib import Path
from statistics import mean

from alkali_lability_literature import apply_mutations, read_chain, substitutions_from
from alkali_lability_score import (
    UNSTABLE_END,
    geometry_from_chain,
    protein_lability,
    score_chain,
)
from alkali_structure_protection import (
    burial_fractions,
    chain_protection,
    destabilization_rt,
    mutant_protection,
)
from mechanisms import MODULES, score_construct
from mechanisms.common import BASELINE_SCORE

REPO = Path(__file__).resolve().parents[2]
OUTPUT = REPO / "outputs/alkaliprotein/affinity-ligands"
STRUCTURES = OUTPUT / "structures"
DATABASE = REPO / "outputs/alkaliprotein/local-v0.6.2-sequence-review"
RCSB = "https://files.rcsb.org/download/{entry}.cif"


def naoh_ph(molar):
    """pH of a sodium hydroxide solution at 25 degrees, ignoring activity."""
    return 14.0 + math.log10(molar)


CIP_TEMPERATURE_C = 25.0

# Parent ligands. `chain` names the deposited chain whose coordinates carry the
# protection terms; `offset` is where the scored domain starts inside that chain.
PARENTS = {
    "SpA_E": ("4R", "葡萄球菌蛋白 A E 结构域", "1EDI", "A", 0),
    "SpA_D": ("4R", "葡萄球菌蛋白 A D 结构域", "1DEE", "G", 0),
    "SpA_B": ("4R", "葡萄球菌蛋白 A B 结构域", "1BDD", "A", 1),
    "SpA_C": ("4R", "葡萄球菌蛋白 A C 结构域", "4NPD", "A", 0),
    "SpA_Z": ("4R", "蛋白 A Z 结构域（B 的 A1V/G29A 工程体）", "2SPZ", "A", 0),
    "SpG_B1": ("5R", "链球菌蛋白 G B1 结构域", "1PGB", "A", 1),
    "SpG_C2": ("5R", "链球菌蛋白 G C2 结构域", "1FCC", "B", 0),
    "SpG_C3": ("5R", "链球菌蛋白 G 第三 IgG 结构域", "1IGD", "A", 6),
    "ProtL_B1": ("6R", "蛋白 L B1 结构域", "2PTL", "A", 14),
    "ProtL_C": ("6R", "蛋白 L C 型结构域（1HEZ 中与 Fab 结合的链）", "1HEZ", "E", 0),
    "Sso7d": ("7R", "Sso7d（Affitin / Nanofitin 骨架）", "1SSO", "A", 0),
    "Affitin_H4": ("7R", "Affitin H4（抗溶菌酶）", "4CJ2", "C", 10),
    "Streptavidin": ("8R", "链霉亲和素核心（Strep-Tactin 母体）", "1KL3", "A", 0),
    "VHH_framework": ("9R", "VHH 框架参考（不是任何商品化配基）", "6OS1", "B", 0),
}

# Protein L domains as written in US 2024/0391984 A1, which numbers positions 10,
# 45 and 60 on these full-length sequences.
PROTEIN_L = {
    "B1": "SEEEVTIKANLIFANGSTQTAEFKGTFEKATSEAYAYADTLKKDNGEYTVDVADKGYTLNIKFAGKEKTPEE",
    "B2": "PKEEVTIKANLIYADGKTQTAEFKGTFEEAAAEAYRYADALKKDNGEYTVDVADKGYTLNIKFAGKEKTPEE",
    "B3": "PKEEVTIKANLIYADGKTQTAEFKGTFEEATAEAYRYADLLAKENGKYTVDVADKGYTLNIKFAGKEKTPEE",
    "B4": "PKEEVTIKANLIYADGKTQTAEFKGTFAEATAEAYRYADLLAKENGKYTADLEDGGYTINIRFAGKKVDEKPEE",
    "B5": "KEQVTIKENIYFEDGTVQTATFKGTFAEATAEAYRYADLLSKENGKYTADLEDGGYTINIRFAGKEEPEE",
    "C2": "PKEEVTIKVNLIFADGKTQTAEFKGTFEEATAKAYAYADLLAKENGEYTADLEDGGNTINIKFAGKETPETPEE",
    "C3": "PKEEVTIKVNLIFADGKIQTAEFKGTFEEATAKAYAYANLLAKENGEYTADLEDGGNTINIKFAGKETPETPEE",
    "C4": "PKEEVTIKVNLIFADGKTQTAEFKGTFEEATAEAYRYADLLAKVNGEYTADLEDGGYTINIKFAGKEQPGENPG",
    "D1": "PKEEVTIKANLIFADGKTQTAEFKGTFEEATAEAYRYADLLAKVNGEYTADLEDGGYTINIKFAGKEQPGEN",
}
# B5 drops the first residue of the aligned numbering, so its positions shift by one.
PROTEIN_L_SHIFT = {"B5": -1}

# Remaining binding capacity after 100 cycles of 0.1 M NaOH, US 2024/0391984 A1
# tables 2, 4, 6 and 8. Keys are the substituted positions in aligned numbering.
PROTEIN_L_CAPACITY = {
    "B3": {
        (("Y", 10), ("A", 45), ("Y", 60)): 66,
        (("Y", 10), ("H", 45), ("Y", 60)): 66,
        (("Q", 10), ("H", 45), ("Y", 60)): 61,
        (("Q", 10), ("A", 45), ("Y", 60)): 61,
        (("Y", 10), ("H", 45), ("Q", 60)): 58,
        (("Y", 10), ("N", 45), ("Y", 60)): 58,
        (("Q", 10), ("H", 45), ("Q", 60)): 56,
        (("Y", 10), ("A", 45), ("Q", 60)): 56,
        (("N", 10), ("H", 45), ("Y", 60)): 54,
        (("N", 10), ("A", 45), ("Y", 60)): 54,
        (("Q", 10), ("N", 45), ("Y", 60)): 52,
        (("Q", 10), ("A", 45), ("Q", 60)): 51,
        (("Y", 10), ("H", 45), ("N", 60)): 49,
        (("Y", 10), ("N", 45), ("Q", 60)): 48,
        (("N", 10), ("H", 45), ("Q", 60)): 47,
        (("Q", 10), ("H", 45), ("N", 60)): 46,
        (("N", 10), ("A", 45), ("Q", 60)): 46,
        (("Y", 10), ("A", 45), ("N", 60)): 45,
        (("Q", 10), ("N", 45), ("Q", 60)): 43,
        (("N", 10), ("N", 45), ("Y", 60)): 42,
        (("N", 10), ("H", 45), ("N", 60)): 41,
        (("Q", 10), ("A", 45), ("N", 60)): 39,
        (("N", 10), ("A", 45), ("N", 60)): 38,
        (("Y", 10), ("N", 45), ("N", 60)): 37,
        (("N", 10), ("N", 45), ("Q", 60)): 33,
        (("Q", 10), ("N", 45), ("N", 60)): 31,
        (("N", 10), ("N", 45), ("N", 60)): 27,
    },
    "B1": {
        (("Y", 10), ("H", 45), ("Y", 60)): 43,
        (("Q", 10), ("A", 45), ("Q", 60)): 25,
        (("N", 10), ("N", 45), ("N", 60)): 7,
    },
    "B2": {
        (("Y", 10), ("H", 45), ("Y", 60)): 61,
        (("Q", 10), ("A", 45), ("Q", 60)): 47,
        (("N", 10), ("N", 45), ("N", 60)): 17,
    },
    "B4": {
        (("Y", 10), ("H", 45), ("Y", 60)): 57,
        (("Q", 10), ("A", 45), ("Q", 60)): 40,
        (("N", 10), ("N", 45), ("N", 60)): 22,
    },
    "B5": {
        (("Y", 10), ("H", 45), ("Y", 60)): 42,
        (("N", 10), ("H", 45), ("N", 60)): 29,
        (("Q", 10), ("A", 45), ("Q", 60)): 21,
        (("N", 10), ("N", 45), ("N", 60)): 16,
    },
    "C2": {
        (("Y", 10), ("H", 45), ("Y", 57), ("Y", 60)): 61,
        (("Q", 10), ("A", 45), ("Y", 57), ("Q", 60)): 54,
        (("Y", 10), ("H", 45), ("Y", 60)): 36,
        (("N", 10), ("N", 45), ("Y", 57), ("N", 60)): 32,
        (("Q", 10), ("A", 45), ("Q", 60)): 24,
        (("N", 10), ("N", 45), ("N", 60)): 10,
    },
    "C3": {
        (("Y", 10), ("D", 39), ("H", 45), ("Y", 57), ("Y", 60)): 67,
        (("Q", 10), ("D", 39), ("A", 45), ("Y", 57), ("Q", 60)): 62,
        (("Y", 10), ("H", 45), ("Y", 60)): 42,
        (("N", 10), ("D", 39), ("N", 45), ("Y", 57), ("N", 60)): 38,
        (("Q", 10), ("A", 45), ("Q", 60)): 22,
        (("N", 10), ("N", 45), ("N", 60)): 9,
    },
    "C4": {
        (("Y", 10), ("H", 45), ("Y", 60)): 56,
        (("Q", 10), ("A", 45), ("Q", 60)): 56,
        (("N", 10), ("N", 45), ("N", 60)): 33,
    },
    "D1": {
        (("Y", 10), ("H", 45), ("Y", 60)): 54,
        (("Q", 10), ("A", 45), ("Q", 60)): 47,
        (("N", 10), ("N", 45), ("N", 60)): 23,
    },
}

# Gülich et al. 2002 numbered the C2 domain from its second residue in 1FCC chain B.
SPG_C2_OFFSET = 1
SPG_C2_MUTANTS = {
    "C2": [],
    "C2 N7A": ["N7A"],
    "C2 N34A": ["N34A"],
    "C2 N36A": ["N36A"],
    "C2 N7,36A": ["N7A", "N36A"],
    "C2 N7,36A D35E": ["N7A", "N36A", "D35E"],
    "C2 N7,36A D39E": ["N7A", "N36A", "D39E"],
    "C2 N7,36A D21,45,46E": ["N7A", "N36A", "D21E", "D45E", "D46E"],
    "C2 N7,36A Q31A": ["N7A", "N36A", "Q31A"],
}
# Figure 3 of the same paper, read as an order rather than as numbers.
SPG_C2_ORDER = [
    ("C2 N36A", "C2", "N36A 在 28 分钟后仍有约 90% 容量，野生型 18 分钟后只剩约 30%"),
    ("C2 N7,36A", "C2", "双突变与 N36A 表现相同"),
    ("C2 N7,36A", "C2 N7A", "N7A 的衰减与野生型相同"),
    ("C2", "C2 N34A", "N34A 的容量下降比野生型更快"),
]

# Protein A C-domain ligands used commercially. Positions follow the 58-residue
# C domain in 4NPD.
SPA_C_MUTANTS = {
    "C": [],
    "C G29A": ["G29A"],
    "C G29A/S33E": ["G29A", "S33E"],
    "C G29A/D36R": ["G29A", "D36R"],
}

DATABASE_PANELS = {
    "synthetic_three_helix_haptoglobin_affinity": (
        "三螺旋合成配基（US 2026/0200997 A1）",
        "bli_binding_response",
        0.25,
        8.0,
    ),
    "synthetic_tpr_ch1_affinity": (
        "TPR 支架 CH1 结合配基（US 2025/0059258 A1）",
        "bli_binding_response",
        0.1,
        24.0,
    ),
    "anti_human_growth_hormone_vhh": (
        "抗生长激素 VHH 配基（CN 202311630170）",
        "column_dbc10",
        None,
        None,
    ),
}

# Ligands in daily use whose sequence no public source gives.
UNDISCLOSED = [
    ("CaptureSelect CH1-XL", "CH1", "Thermo 公布配基是 12–15 kDa 骆驼 VHH，未公开序列或结构"),
    ("Praesto 70 CH1", "CH1", "Purolite 未公开配基信息"),
    (
        "MabSelect SuRe / PrismA",
        "Protein A",
        "Cytiva 只说明是 B 结构域多聚体并做过碱稳定改造，未公开突变清单",
    ),
    ("KanCapA", "Protein A", "Kaneka 公布是 C 结构域五聚体且含 G29A，其余改造未公开"),
    ("Amsphere A3", "Protein A", "JSR 未公开配基序列"),
    ("KappaSelect / LambdaFabSelect", "轻链", "Cytiva 未公开 VHH 序列"),
    ("Strep-Tactin XT", "Strep-tag", "IBA 未公开 XT 代的突变清单；本表只给链霉亲和素核心"),
]


# Complexes with an antibody fragment. `shift` turns the complex numbering into the
# parent numbering used in PARENTS.
INTERFACES = {
    "SpA_B": ("1FC2", "A", ("B",), 1, "Fc"),
    "SpA_D": ("1DEE", "G", ("C", "D"), 0, "VH3 Fab"),
    "SpG_C2": ("1FCC", "B", ("A",), 0, "Fc"),
    "SpG_C3": ("1IGC", "C", ("A", "B"), 0, "Fab CH1"),
    "ProtL_C": ("1HEZ", "E", ("A",), 0, "κ 轻链 VL"),
}
CONTACT_A = 4.5


def fetch_structure(entry):
    path = STRUCTURES / f"{entry}.cif"
    if not path.exists():
        STRUCTURES.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(RCSB.format(entry=entry), timeout=120) as response:
            path.write_bytes(response.read())
    return path


def entity_sequence(path, chain_id):
    """Deposited polymer sequence of one label chain, unmodelled residues included."""
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    document = MMCIF2Dict(str(path))
    entities = dict(
        zip(document["_struct_asym.id"], document["_struct_asym.entity_id"], strict=True)
    )
    polymers = dict(
        zip(
            document["_entity_poly.entity_id"],
            document["_entity_poly.pdbx_seq_one_letter_code_can"],
            strict=True,
        )
    )
    return "".join(polymers[entities[chain_id]].split())


@cache
def _parent_context(entry, chain_id):
    path = fetch_structure(entry)
    chain = read_chain(path, chain_id)
    sequence = entity_sequence(path, chain_id)
    return {
        "sequence": sequence,
        "protection": chain_protection(chain, sequence),
        "burial": burial_fractions(chain, sequence),
        "attack": geometry_from_chain(chain, sequence),
    }


def parent_context(entry, chain_id):
    """Protection, burial and attack geometry of one deposited chain.

    Generalizes alkali_lability_literature.z_context, which hard-codes the Z domain.
    Callers get a copy, so a variant cannot rewrite the cached parent.
    """
    return copy.deepcopy(_parent_context(entry, chain_id))


def carried_geometry(variant, context):
    """Carry the parent geometry onto an equal-length variant of the same scaffold."""
    substituted = substitutions_from(context["sequence"], variant)
    erosion = destabilization_rt(substituted, context["sequence"], context["burial"])
    protected = mutant_protection(context["protection"], set(substituted), erosion_rt=erosion)
    geometry = {
        position: dict(observed)
        for position, observed in context["attack"].items()
        if position not in substituted
    }
    for position, entry in protected.items():
        row = geometry.setdefault(position, {})
        row["retardation_factor"] = entry["retardation_factor"]
        row["successor_nitrogen_bonded"] = entry["successor_nitrogen_bonded"]
    return geometry


def interface_positions(entry, ligand_chain, partners, shift):
    """Ligand residues with a heavy atom within 4.5 angstroms of the antibody."""
    from Bio.PDB import MMCIFParser, NeighborSearch

    parser = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False)
    model = parser.get_structure(entry, str(fetch_structure(entry)))[0]
    partner_atoms = [
        atom for chain_id in partners for atom in model[chain_id].get_atoms() if atom.element != "H"
    ]
    search = NeighborSearch(partner_atoms)
    touching = set()
    for residue in model[ligand_chain]:
        if residue.id[0] != " ":
            continue
        if any(atom.element != "H" and search.search(atom.coord, CONTACT_A) for atom in residue):
            touching.add(residue.id[1] + shift)
    return sorted(touching)


def interface_overlap(parent):
    """Which of the parent's applied sites sit on the antibody-binding surface."""
    if parent["ligand"] not in INTERFACES:
        return None
    entry, ligand_chain, partners, shift, partner_name = INTERFACES[parent["ligand"]]
    contacts = set(interface_positions(entry, ligand_chain, partners, shift))
    sequence = parent["sequence"]
    hot = [
        row
        for row in parent["top_sites"]
        if row["score"] >= 7.5 and any(p in contacts for p in range(row["start"], row["end"] + 1))
    ]
    asn = [position for position, residue in enumerate(sequence, 1) if residue == "N"]
    return {
        "ligand": parent["ligand"],
        "complex": f"{entry}:{ligand_chain}",
        "partner": partner_name,
        "contact_residues": len(contacts),
        "contact_asn": [position for position in asn if position in contacts],
        "contact_ng": [position for position in parent["ng_motifs"] if position in contacts],
        "hot_sites_on_interface": [
            {
                "module": row["module"],
                "residues": row["residues"],
                "start": row["start"],
                "score": row["score"],
            }
            for row in hot
        ],
    }


def spearman(xs, ys):
    def ranks(values):
        order = sorted(range(len(values)), key=values.__getitem__)
        out = [0.0] * len(values)
        index = 0
        while index < len(order):
            stop = index
            while stop + 1 < len(order) and values[order[stop + 1]] == values[order[index]]:
                stop += 1
            for position in range(index, stop + 1):
                out[order[position]] = (index + stop) / 2
            index = stop + 1
        return out

    if len(xs) < 3:
        return None
    rx, ry = ranks(xs), ranks(ys)
    mx, my = mean(rx), mean(ry)
    numerator = sum((a - mx) * (b - my) for a, b in zip(rx, ry, strict=True))
    denominator = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return numerator / denominator if denominator else None


def pair_accuracy(points):
    """Share of unequal capacity pairs where the more durable one scores lower.

    A tie on the score is neither a hit nor a miss. It is counted separately, so a
    component that cannot tell two variants apart stays visible.
    """
    correct = tied = total = 0
    for left in points:
        for right in points:
            if left["capacity"] <= right["capacity"]:
                continue
            total += 1
            if left["score"] == right["score"]:
                tied += 1
            elif left["score"] < right["score"]:
                correct += 1
    if not total:
        return None
    return {"correct": correct, "tied": tied, "total": total}


def residue_components(sequence):
    """Excess lability of Asn, Asp and Gln over the 2000-day placeholder.

    Each component is the sum of (site score − placeholder) divided by the chain
    length, so it is on the same scale as the protein score and the three of them
    plus the placeholder reconstitute that score. Asn is the deamidation term the
    alkaline-wash comparisons use. Asp is the borrowed pentapeptide ranking of
    isomerization. Gln is the tenfold-slower term, which can fall below the
    placeholder when the tenfold rule outruns 2000 days.
    """
    excess = {"N": 0.0, "D": 0.0, "Q": 0.0}
    for row in score_chain(sequence)["residues"]:
        if row["residue"] in excess:
            excess[row["residue"]] += row["sequence_score"] - BASELINE_SCORE
    length = len(sequence)
    return {residue: value / length for residue, value in excess.items()}


def rank_against(points, score_of):
    """Spearman and pairwise order of one component against a measured capacity."""
    scored = [{"capacity": point["capacity"], "score": score_of(point)} for point in points]
    return {
        "spearman": spearman(
            [point["score"] for point in scored], [point["capacity"] for point in scored]
        ),
        "pairs": pair_accuracy(scored),
    }


def hotspots(sequence, exposure, limit=6):
    """Top sites of the coordinated report, with the module that raised each one."""
    report = score_construct(sequence, exposure=exposure)
    best = {}
    for code, module in report["modules"].items():
        for site in module["sites"]:
            if not site["applied"]:
                continue
            key = (site["start"], site["end"])
            if key not in best or site["score"] > best[key]["score"]:
                best[key] = {
                    "module": code,
                    "start": site["start"],
                    "end": site["end"],
                    "residues": site["residues"],
                    "mechanism": site["mechanism"],
                    "score": site["score"],
                }
    ranked = sorted(best.values(), key=lambda row: -row["score"])[:limit]
    return report, ranked


def module_scores(report):
    return {code: report["modules"][code]["protein_score"] for code in MODULES}


def score_parent(name, exposure):
    family, label, entry, chain_id, offset = PARENTS[name]
    context = parent_context(entry, chain_id)
    sequence = context["sequence"]
    report, ranked = hotspots(sequence, exposure)
    scored = score_chain(sequence, carried_geometry(sequence, context))
    return {
        "ligand": name,
        "family": family,
        "label": label,
        "pdb": f"{entry}:{chain_id}",
        "domain_offset": offset,
        "length": len(sequence),
        "sequence": sequence,
        "sequence_score": protein_lability(scored)["protein_score"],
        "structure_score": protein_lability(scored, field="structure_score")["protein_score"],
        "modules": module_scores(report),
        "chemical_prior": report["chemical_prior"],
        "asn_count": sequence.count("N"),
        "ng_motifs": [i + 1 for i in range(len(sequence) - 1) if sequence[i : i + 2] == "NG"],
        "top_sites": ranked,
        "context": context,
    }


def protein_l_variants(exposure):
    """Score every Protein L variant the patent reports a remaining capacity for."""
    context = parent_context("2PTL", "A")
    scaffold = context["sequence"]
    # 2PTL carries the inter-domain linker before B1 and stops short of its tail, so
    # the overlap is anchored on the shared core rather than on the whole domain.
    anchor = scaffold.find(PROTEIN_L["B1"][:40])
    rows = []
    for domain, capacities in PROTEIN_L_CAPACITY.items():
        parent = PROTEIN_L[domain]
        shift = PROTEIN_L_SHIFT.get(domain, 0)
        for substitutions, capacity in capacities.items():
            tokens = []
            for replacement, position in substitutions:
                index = position + shift - 1
                if parent[index] != "N":
                    raise ValueError(f"{domain} position {position} is {parent[index]}, not Asn")
                if replacement != "N":
                    tokens.append(f"N{position + shift}{replacement}")
            variant = apply_mutations(parent, tokens)
            components = residue_components(variant)
            row = {
                "domain": domain,
                "variant": "".join(replacement for replacement, _ in substitutions),
                "mutations": tokens,
                "capacity": capacity,
                "sequence_score": protein_lability(score_chain(variant))["protein_score"],
                "asn": components["N"],
                "asp": components["D"],
                "gln": components["Q"],
                "asn_count": variant.count("N"),
                "ng_motifs": [i + 1 for i in range(len(variant) - 1) if variant[i : i + 2] == "NG"],
            }
            if domain == "B1" and anchor >= 0:
                on_scaffold = scaffold[:anchor] + variant[: len(scaffold) - anchor]
                if not tokens and on_scaffold != scaffold:
                    raise ValueError("Protein L B1 does not sit on the 2PTL scaffold")
                row["structure_score"] = protein_lability(
                    score_chain(on_scaffold, carried_geometry(on_scaffold, context)),
                    field="structure_score",
                )["protein_score"]
            rows.append(row)
    rows.sort(key=lambda row: (row["domain"], -row["capacity"]))
    by_domain = {}
    for domain in PROTEIN_L_CAPACITY:
        points = [row for row in rows if row["domain"] == domain]
        by_domain[domain] = {
            "variants": len(points),
            "asn_deamidation": rank_against(points, lambda row: row["asn"]),
            "full_score": rank_against(points, lambda row: row["sequence_score"]),
        }
    # The same three substitutions in nine different domains. The Asn component only
    # ranks the Asn–Gly motifs that remain; the capacity gap between scaffolds needs
    # the fold, and deposited geometry is carried for B1 only.
    across_domains = {}
    for variant in ("YHY", "QAQ", "NNN"):
        points = [row for row in rows if row["variant"] == variant]
        if len(points) >= 3:
            across_domains[variant] = {
                "domains": len(points),
                "asn_deamidation": rank_against(points, lambda row: row["asn"]),
                "full_score": rank_against(points, lambda row: row["sequence_score"]),
                "remaining_asn_gly": {row["domain"]: row["ng_motifs"] for row in points},
            }
    within_pairs = {"correct": 0, "tied": 0, "total": 0}
    for domain in PROTEIN_L_CAPACITY:
        counted = by_domain[domain]["asn_deamidation"]["pairs"]
        if counted:
            for key in within_pairs:
                within_pairs[key] += counted[key]
    unexplained = []
    for domain in PROTEIN_L_CAPACITY:
        by_name = {row["variant"]: row for row in rows if row["domain"] == domain}
        if "YHY" in by_name and "QAQ" in by_name:
            tyrosine, glutamine = by_name["YHY"], by_name["QAQ"]
            unexplained.append(
                {
                    "domain": domain,
                    "YHY_capacity": tyrosine["capacity"],
                    "QAQ_capacity": glutamine["capacity"],
                    "asn_equal": tyrosine["asn"] == glutamine["asn"],
                    "asp_YHY": tyrosine["asp"],
                    "asp_QAQ": glutamine["asp"],
                    "gln_YHY": tyrosine["gln"],
                    "gln_QAQ": glutamine["gln"],
                }
            )
    return {
        "score_definitions": {
            "full_score": "M1_sequence_mean",
            "asn_deamidation": "M1_asn_component",
        },
        "source": "US 2024/0391984 A1 表 2、4、6、8；0.1 M NaOH，100 个循环后的剩余结合容量",
        "comparison": "asn_deamidation",
        "variants": len(rows),
        "within_domain_asn_pairs": within_pairs,
        "same_substitutions_across_domains": across_domains,
        "tyrosine_over_glutamine_unexplained": {
            "note": (
                "YHY 和 QAQ 去掉同一批 Asn，Asn 分量相同。容量差留在这里："
                "60 位酪氨酸比谷氨酰胺更耐碱，五肽表没有这个次序。"
                "两者蛋白分的差别来自 44 位 Asp 的后继残基，不是 60 位本身。"
            ),
            "domains": unexplained,
        },
        "by_domain": by_domain,
        "rows": rows,
    }


def protein_g_variants(exposure):
    context = parent_context("1FCC", "B")
    scaffold = context["sequence"]
    scores = {}
    for name, tokens in SPG_C2_MUTANTS.items():
        shifted = [f"{t[0]}{int(t[1:-1]) + SPG_C2_OFFSET}{t[-1]}" for t in tokens]
        variant = apply_mutations(scaffold, shifted)
        scored = score_chain(variant, carried_geometry(variant, context))
        components = residue_components(variant)
        scores[name] = {
            "mutations": tokens,
            "sequence_score": protein_lability(score_chain(variant))["protein_score"],
            "structure_score": protein_lability(scored, field="structure_score")["protein_score"],
            "asn": components["N"],
            "asp": components["D"],
            "gln": components["Q"],
        }
    pairs = []
    for more, less, evidence in SPG_C2_ORDER:
        pairs.append(
            {
                "more_durable": more,
                "less_durable": less,
                "more_score": scores[more]["structure_score"],
                "less_score": scores[less]["structure_score"],
                "correct": scores[more]["structure_score"] < scores[less]["structure_score"],
                "margin": scores[less]["structure_score"] - scores[more]["structure_score"],
                "evidence": evidence,
            }
        )
    _, ranked = hotspots(scaffold, exposure)
    return {
        "source": "Gülich 等 2002（Protein Eng 15:835）图 3 的先后关系，不是数值",
        "parent": "1FCC:B",
        "parent_top_sites": ranked,
        "asn_positions_gulich": [
            position - SPG_C2_OFFSET
            for position, residue in enumerate(scaffold, 1)
            if residue == "N"
        ],
        "variants": scores,
        "pairs": pairs,
        "correct": sum(pair["correct"] for pair in pairs),
        "total": len(pairs),
        "second_generation": {
            name: {
                "asn_change": scores[name]["asn"] - parent_score["asn"],
                "asp_change": scores[name]["asp"] - parent_score["asp"],
                "gln_change": scores[name]["gln"] - parent_score["gln"],
                "full_score_change": (
                    scores[name]["structure_score"] - parent_score["structure_score"]
                ),
            }
            for name, parent_score in ((name, scores["C2 N7,36A"]) for name in SPG_C2_MUTANTS)
            if name.startswith("C2 N7,36A ")
        },
        "second_generation_note": (
            "N7,36A 上再换 Asp→Glu 时，D39E 和 D21,45,46E 的 Asn 分量不变，"
            "和论文里容量没有再提高一致。D35E 的 Asn 分量降 0.024，"
            "因为它改掉了剩下的 Asn34 的后继残基。"
            "蛋白分的下降来自 Asp 异构化项；Q31A 的下降来自 Gln 项。"
            "这两项是借用的五肽排序，不是这次清洗测到的量。"
        ),
    }


def protein_a_variants(exposure):
    context = parent_context("4NPD", "A")
    scaffold = context["sequence"]
    rows = {}
    for name, tokens in SPA_C_MUTANTS.items():
        variant = apply_mutations(scaffold, tokens)
        scored = score_chain(variant, carried_geometry(variant, context))
        rows[name] = {
            "mutations": tokens,
            "sequence_score": protein_lability(score_chain(variant))["protein_score"],
            "structure_score": protein_lability(scored, field="structure_score")["protein_score"],
        }
    _, ranked = hotspots(scaffold, exposure)
    return {
        "source": "C 结构域工程突变见 Tsukamoto 等 2012 与 Kaneka KanCapA 产品说明",
        "parent": "4NPD:A",
        "parent_top_sites": ranked,
        "variants": rows,
        "note": (
            "G29A、S33E、D36R 的目的是去掉 VH3 Fab 结合，不是去掉碱敏位点；分数基本不动即为预期。"
        ),
    }


def condition_verdict(group):
    """Compare each predictor against the same observations, including ties.

    The historical one-residue heuristic describes the M1 mean only. It is not
    an experimental detection limit or a filter on a different predictor.
    """
    if not group:
        raise ValueError("A comparison needs at least one measurement")
    lengths = {row["length"] for row in group}
    ceiling = (UNSTABLE_END - BASELINE_SCORE) / min(lengths) if len(lengths) == 1 else None
    y = [r["retention_percent"] for r in group]
    comparisons = {}
    for key in ("sequence_score", "asn", "asn_count"):
        x = [r[key] for r in group]
        pairs = pair_accuracy(
            [{"capacity": r["retention_percent"], "score": r[key]} for r in group]
        )
        comparisons[key] = {
            "span": max(x) - min(x),
            "distinct": len(set(x)),
            "spearman": spearman(x, y),
            "pairs": pairs,
        }
    span = comparisons["sequence_score"]["span"]
    return {
        "variants": len(group),
        "status": "compared" if comparisons["asn"]["spearman"] is not None else "unresolved",
        "scope": "exploratory_m1_and_count_only",
        "score_span": span,
        "one_residue_ceiling": ceiling,
        "below_legacy_heuristic": None if ceiling is None else span < ceiling,
        "comparisons": comparisons,
        "asn_deamidation": comparisons["asn"],
    }


def direct_point(row):
    return (
        row["evidence_role"] == "direct"
        and not row["duplicate_of"]
        and row["unit"] == "percent"
        and row["label_kind"] == "point"
        and bool(row["value"])
        and math.isfinite(float(row["value"]))
    )


def database_panels(include_rows=False):
    """Variant panels in the local database that carry both a sequence and a readout."""
    constructs = {
        c["construct_id"]: c for c in csv.DictReader((DATABASE / "constructs.csv").open())
    }
    chains = defaultdict(list)
    for chain in csv.DictReader((DATABASE / "chains.csv").open()):
        chains[chain["construct_id"]].append(chain)
    exposures = {e["exposure_id"]: e for e in csv.DictReader((DATABASE / "exposures.csv").open())}
    grouped = defaultdict(list)
    for observation in csv.DictReader((DATABASE / "observations.csv").open()):
        grouped[observation["family_id"]].append(observation)
    panels = {}
    for family, (label, task, molar, hours) in DATABASE_PANELS.items():
        rows = []
        for observation in grouped.get(family, ()):
            sequences = [
                c["sequence"] for c in chains[observation["construct_id"]] if c["sequence"]
            ]
            if (
                observation["task_id"] != task
                or not direct_point(observation)
                or len(sequences) != 1
            ):
                continue
            exposure_row = exposures[observation["exposure_id"]]
            strength = float(exposure_row["alkali_molar"]) if exposure_row["alkali_molar"] else None
            duration = float(exposure_row["duration_h"]) if exposure_row["duration_h"] else None
            if strength is None or duration is None:
                continue
            if molar is not None and strength != molar:
                continue
            if hours is not None and duration != hours:
                continue
            sequence = sequences[0]
            components = residue_components(sequence)
            rows.append(
                {
                    "construct": constructs[observation["construct_id"]]["construct_name"],
                    "retention_percent": float(observation["value"]),
                    "naoh_molar": strength,
                    "duration_h": duration,
                    "sequence_status": constructs[observation["construct_id"]]["sequence_status"],
                    "protocol_key": (
                        observation["study_id"],
                        observation["readout_id"],
                        observation["denominator"],
                        exposure_row["exposure_id"],
                    ),
                    "sequence_score": protein_lability(score_chain(sequence))["protein_score"],
                    "asn": components["N"],
                    "asp": components["D"],
                    "gln": components["Q"],
                    "asn_count": sequence.count("N"),
                    "length": len(sequence),
                }
            )
        if not rows:
            continue
        # Variants are only comparable inside one alkali strength and contact time.
        conditions = defaultdict(list)
        for row in rows:
            conditions[(row["naoh_molar"], row["duration_h"])].append(row)
        if any(len({r["protocol_key"] for r in group}) != 1 for group in conditions.values()):
            raise ValueError("Several protocols share a concentration and duration")
        panels[family] = {
            "database_snapshot": DATABASE.name,
            "sequence_status": sorted({r["sequence_status"] for r in rows}),
            "label": label,
            "readout": task,
            "measurements": len(rows),
            "by_condition": {
                f"{shown_molar or '?'}M_{shown_hours or '?'}h": condition_verdict(group)
                for (shown_molar, shown_hours), group in sorted(
                    conditions.items(), key=lambda item: (-len(item[1]), str(item[0]))
                )
            },
        }
        if include_rows:
            panels[family]["rows"] = sorted(rows, key=lambda row: -row["retention_percent"])
    return panels


def strip(value):
    if isinstance(value, dict):
        return {key: strip(item) for key, item in value.items() if key != "context"}
    if isinstance(value, list):
        return [strip(item) for item in value]
    if isinstance(value, float):
        return round(value, 4)
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--naoh-molar", type=float, default=0.1)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    exposure = {
        "ph": naoh_ph(args.naoh_molar),
        "temperature_c": CIP_TEMPERATURE_C,
        "alkali": "sodium_hydroxide",
    }
    parents = [score_parent(name, exposure) for name in PARENTS]
    summary = {
        "exposure": exposure | {"naoh_molar": args.naoh_molar},
        "parents": strip(parents),
        "protein_l": protein_l_variants(exposure),
        "protein_g": protein_g_variants(exposure),
        "protein_a": protein_a_variants(exposure),
        "database_panels": database_panels(),
        "binding_surface": [
            row for row in (interface_overlap(parent) for parent in parents) if row
        ],
        "not_scorable": [
            {"ligand": name, "target": target, "reason": reason}
            for name, target, reason in UNDISCLOSED
        ],
    }
    (args.output / "summary.json").write_text(
        json.dumps(strip(summary), indent=2, ensure_ascii=False), encoding="utf-8"
    )
    with (args.output / "parents.tsv").open("w", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            ["ligand", "pdb", "length", "asn", "ng", "sequence_score", "structure_score"]
            + list(MODULES)
        )
        for row in parents:
            writer.writerow(
                [
                    row["ligand"],
                    row["pdb"],
                    row["length"],
                    row["asn_count"],
                    len(row["ng_motifs"]),
                    round(row["sequence_score"], 3),
                    round(row["structure_score"], 3),
                ]
                + [round(row["modules"][code], 3) for code in MODULES]
            )
    with (args.output / "protein_l_variants.tsv").open("w", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "domain",
                "variant",
                "capacity_percent",
                "sequence_score",
                "asn_component",
                "asp_component",
                "gln_component",
                "asn_count",
                "ng",
            ]
        )
        for row in summary["protein_l"]["rows"]:
            writer.writerow(
                [
                    row["domain"],
                    row["variant"],
                    row["capacity"],
                    round(row["sequence_score"], 3),
                    round(row["asn"], 4),
                    round(row["asp"], 4),
                    round(row["gln"], 4),
                    row["asn_count"],
                    len(row["ng_motifs"]),
                ]
            )
    print(json.dumps(strip(summary), indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
