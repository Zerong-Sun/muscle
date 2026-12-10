"""Run the four mechanism modules on one chain and report them side by side.

The modules stay independent: each keeps its own sites, units and protein score.
The only cross-module step is chemical, not numerical: M3 hands its dehydroalanine
intermediates to M4. The chemical prior is the highest module protein score and
names the module that set it. Half-lives, bands and scores of different modules are
never added, averaged or turned into a retained fraction; there are no calibrated
weights for that, and the prior is not an integrity index.
"""

import math

from . import m1_deamidation, m2_cleavage, m3_elimination, m4_crosslink_oxidation
from .common import canonical_sequence, normalize_exposure

MODULES = ("M1", "M2", "M3", "M4")
# Operationalization: a disulfide S-S bond is about 2.05 angstrom.
DISULFIDE_MAX_A = 2.5
COMBINATION = "max_of_module_protein_scores"
PRIOR_STATUS = "ranking_prior_not_calibrated"


def disulfide_pairs(chain, sequence):
    """Return Cys pairs whose SG atoms sit within bonding distance."""
    cysteines = []
    for residue in chain:
        if residue.id[0] != " " or residue.get_resname() != "CYS" or "SG" not in residue:
            continue
        position = residue.id[1]
        if 1 <= position <= len(sequence) and sequence[position - 1] == "C":
            cysteines.append((position, residue["SG"].coord))
    pairs = []
    for index, (first, left) in enumerate(cysteines):
        for second, right in cysteines[index + 1 :]:
            distance = math.sqrt(sum((left[axis] - right[axis]) ** 2 for axis in range(3)))
            if distance <= DISULFIDE_MAX_A:
                pairs.append((first, second))
    return pairs


def residue_prior(length, results):
    """Highest module score per residue, for display only.

    A peptide-bond score from M2 is shown on both residues of that bond.
    """
    prior = [0.0] * length
    origin = [None] * length
    for code in MODULES:
        result = results[code]
        for index, score in enumerate(result.unit_scores):
            targets = (index, index + 1) if result.unit == "peptide_bond" else (index,)
            for target in targets:
                if score > prior[target]:
                    prior[target], origin[target] = score, code
    return [
        {"position": index + 1, "score": score, "module": module}
        for index, (score, module) in enumerate(zip(prior, origin, strict=True))
    ]


def chemical_prior(results):
    scored = {
        code: result.protein_score
        for code, result in results.items()
        if result.protein_score is not None
    }
    module = max(scored, key=scored.get)
    return {
        "score": scored[module],
        "module": module,
        "combination": COMBINATION,
        "status": PRIOR_STATUS,
        "rates_summed": False,
    }


def score_construct(
    sequence, *, exposure=None, chain=None, disulfides=None, modifications=None, geometry=None
):
    """Score one chain with M1–M4 and the coordinated chemical prior.

    `chain` is a Biopython chain in the same numbering as `sequence`. It supplies the
    M1 attack geometry and protection, and the disulfides M3 needs, unless those are
    given explicitly through `geometry` and `disulfides`.
    """
    sequence = canonical_sequence(sequence)
    exposure = normalize_exposure(exposure)
    if chain is not None:
        if geometry is None:
            geometry = m1_deamidation.structure_geometry(chain, sequence)
        if disulfides is None:
            disulfides = disulfide_pairs(chain, sequence)
    elimination = m3_elimination.score_sequence(
        sequence, exposure=exposure, disulfides=disulfides, modifications=modifications
    )
    results = {
        "M1": m1_deamidation.score_sequence(sequence, exposure=exposure, geometry=geometry),
        "M2": m2_cleavage.score_sequence(sequence, exposure=exposure),
        "M3": elimination,
        "M4": m4_crosslink_oxidation.score_sequence(
            sequence, exposure=exposure, intermediates=elimination.intermediates
        ),
    }
    return {
        "sequence_length": len(sequence),
        "exposure": exposure,
        "structure": "coordinates" if chain is not None else "sequence_only",
        "disulfides": None if disulfides is None else [list(pair) for pair in disulfides],
        "modules": {code: results[code].to_dict() for code in MODULES},
        "chemical_prior": chemical_prior(results),
        "residue_prior": residue_prior(len(sequence), results),
    }


def summarize(report, *, top=5):
    """Drop per-unit arrays and keep the applied sites with the highest scores."""
    modules = {}
    for code, result in report["modules"].items():
        applied = [entry for entry in result["sites"] if entry["applied"]]
        applied.sort(key=lambda entry: (-entry["score"], entry["start"]))
        modules[code] = {
            "name": result["name"],
            "unit": result["unit"],
            "status": result["status"],
            "protein_score": result["protein_score"],
            "applied_site_count": len(applied),
            "matched_site_count": len(result["sites"]),
            "top_sites": [
                {
                    key: entry[key]
                    for key in ("rule", "mechanism", "start", "end", "residues", "score", "regime")
                }
                for entry in applied[:top]
            ],
            "intermediates": result["intermediates"],
            "sources": [row["paper_id"] for row in result["sources"]],
        }
    return {
        "exposure": report["exposure"],
        "structure": report["structure"],
        "modules": modules,
        "chemical_prior": report["chemical_prior"],
    }
