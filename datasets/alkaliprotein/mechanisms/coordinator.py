"""Run the four mechanism modules on one chain and report them side by side.

Each module keeps its own sites, units and protein score. M3 shares chemical
intermediates with M4, so the results are dependent. The chemical prior reports
the highest supported module score and all tied modules. No combination of these
rules has been calibrated to predict functional retention. Application weights
in alkali_risk_score.py apply to compatible endpoint measurements separately.
"""

import math

from . import m1_deamidation, m2_cleavage, m3_elimination, m4_crosslink_oxidation
from .common import UNSPECIFIED_DAYS, canonical_sequence, normalize_exposure

MODULES = ("M1", "M2", "M3", "M4")
# Operationalization: a disulfide S-S bond is about 2.05 angstrom.
DISULFIDE_MAX_A = 2.5
COMBINATION = "max_of_module_protein_scores"
# A deciding module that reaches more than twice as many units as the half-life
# module is reporting coverage, not speed.
COVERAGE_FLAG_RATIO = 2.0
PRIOR_STATUS = "ranking_prior_not_calibrated"


def _sulfur_atoms(chain, *, numbered=True):
    """Yield Cys SG coordinates. A numbered chain must map residues to sequence indices."""
    for residue in chain:
        hetero, position, insertion = residue.id
        if hetero != " " or residue.get_resname() != "CYS":
            continue
        if numbered and insertion != " ":
            raise ValueError(f"Residue {position} has insertion code {insertion!r}")
        if "SG" in residue:
            yield position, residue["SG"].coord


def _bonded(left, right):
    return math.dist(left, right) <= DISULFIDE_MAX_A


def disulfide_pairs(chain, sequence):
    """Return Cys pairs of this chain whose SG atoms sit within bonding distance."""
    cysteines = [
        (position, coord)
        for position, coord in _sulfur_atoms(chain)
        if 1 <= position <= len(sequence) and sequence[position - 1] == "C"
    ]
    pairs = []
    for index, (first, left) in enumerate(cysteines):
        for second, right in cysteines[index + 1 :]:
            if _bonded(left, right):
                pairs.append((first, second))
    return pairs


def interchain_disulfides(chain, sequence):
    """Return Cys positions of this chain bonded to a Cys in another chain of the model."""
    model = chain.get_parent()
    if model is None:
        return []
    others = [
        coord
        for other in model
        if other.id != chain.id
        for _, coord in _sulfur_atoms(other, numbered=False)
    ]
    return sorted(
        position
        for position, coord in _sulfur_atoms(chain)
        if 1 <= position <= len(sequence)
        and sequence[position - 1] == "C"
        and any(_bonded(coord, other) for other in others)
    )


def _supported(entry):
    """An applied rule needs a non-placeholder input, regardless of score magnitude."""
    if not entry["applied"] or entry["score"] is None:
        return False
    # M1 appends geometry annotations to its original basis. A geometry adjustment
    # does not turn a missing table entry into evidence.
    basis = (entry.get("basis") or "").partition("+")[0]
    if not basis:
        return entry.get("half_life_days") != UNSPECIFIED_DAYS
    return basis not in {
        "no_deamidation_or_isomerization_entry",
        "successor_outside_published_table",
    }


def _covered_units(sites):
    """Return distinct one-based residue or bond starts, even for overlapping rules."""
    return {entry["start"] for entry in sites if _supported(entry)}


def residue_prior(length, results):
    """Highest module score per residue, for display only.

    A peptide-bond score from M2 is shown on both residues of that bond. Preserve
    the legacy numeric display, but never attribute a placeholder to a module.
    """
    prior = [0.0] * length
    origins = [set() for _ in range(length)]
    for code in MODULES:
        result = results[code]
        covered = _covered_units(result.sites)
        for index, score in enumerate(result.unit_scores):
            targets = (index, index + 1) if result.unit == "peptide_bond" else (index,)
            for target in targets:
                if score > prior[target]:
                    prior[target] = score
                    origins[target].clear()
                if score == prior[target] and index + 1 in covered:
                    origins[target].add(code)
    return [
        {
            "position": index + 1,
            "score": score,
            "module": next(iter(codes)) if len(codes) == 1 else None,
            "max_modules": sorted(codes),
        }
        for index, (score, codes) in enumerate(zip(prior, origins, strict=True))
    ]


def module_coverage(result):
    """Share of this module's units that a rule actually reached."""
    if not result.unit_scores:
        return None
    return len(_covered_units(result.sites)) / len(result.unit_scores)


def chemical_prior(results):
    """Highest supported module protein score, with the coverage that produced it.

    A module that gives one ordinal band to a whole residue class scores its mean
    over many units, so the maximum can pick the widest module rather than the
    fastest chemistry. Coverage travels with the prior, and the prior is flagged
    when the deciding module reaches far more units than the half-life module.
    """
    coverage = {code: module_coverage(result) for code, result in results.items()}
    scored = {
        code: result.protein_score
        for code, result in results.items()
        if result.protein_score is not None and coverage[code]
    }
    score = max(scored.values(), default=None)
    # Means computed with different denominators can differ by a rounding error.
    winners = sorted(
        code for code, value in scored.items() if math.isclose(value, score, rel_tol=1e-12)
    )
    module = winners[0] if len(winners) == 1 else None
    reference = coverage.get("M1")
    deciding = coverage.get(module)
    driven = bool(
        module
        and module != "M1"
        and reference is not None
        and deciding is not None
        and deciding > COVERAGE_FLAG_RATIO * reference
    )
    return {
        "score": score,
        "module": module,
        "max_modules": winners,
        "attribution": "unique" if module else ("tie" if winners else "no_evidence"),
        "combination": COMBINATION,
        "status": PRIOR_STATUS,
        "rates_summed": False,
        "module_coverage": coverage,
        "prior_driven_by_coverage": driven,
    }


def score_construct(
    sequence,
    *,
    exposure=None,
    chain=None,
    disulfides=None,
    interchain=None,
    modifications=None,
    geometry=None,
):
    """Score one chain with M1–M4 and the coordinated chemical prior.

    `chain` is a Biopython chain in the same numbering as `sequence`. It supplies the
    M1 attack geometry and protection, the intra-chain disulfides and the Cys bonded
    to other chains of the same model, unless those are given explicitly through
    `geometry`, `disulfides` and `interchain`.
    """
    sequence = canonical_sequence(sequence)
    exposure = normalize_exposure(exposure)
    structure = "external_geometry" if geometry else "sequence_only"
    geometry_source = "external" if geometry else None
    if chain is not None:
        structure = "coordinates"
        if geometry is None:
            geometry = m1_deamidation.structure_geometry(chain, sequence)
            geometry_source = "coordinates" if geometry else None
        if disulfides is None:
            disulfides = disulfide_pairs(chain, sequence)
        if interchain is None:
            interchain = interchain_disulfides(chain, sequence)
    interchain = list(interchain or [])
    elimination = m3_elimination.score_sequence(
        sequence,
        exposure=exposure,
        disulfides=disulfides,
        modifications=modifications,
        interchain_disulfides=interchain,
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
        "structure": structure,
        "geometry_source": geometry_source,
        "disulfides": None if disulfides is None else [list(pair) for pair in disulfides],
        "interchain_disulfides": interchain,
        "modules": {code: results[code].to_dict() for code in MODULES},
        "chemical_prior": chemical_prior(results),
        "residue_prior": residue_prior(len(sequence), results),
    }


def summarize(report, *, top=5):
    """Drop per-unit arrays and show the highest supported sites and raw rule counts."""
    modules = {}
    for code, result in report["modules"].items():
        supported = [entry for entry in result["sites"] if _supported(entry)]
        supported.sort(key=lambda entry: (-entry["score"], entry["start"]))
        modules[code] = {
            "name": result["name"],
            "unit": result["unit"],
            "status": result["status"],
            "protein_score": result["protein_score"],
            "applied_site_count": sum(entry["applied"] for entry in result["sites"]),
            "covered_unit_count": len({entry["start"] for entry in supported}),
            "matched_site_count": len(result["sites"]),
            "top_sites": [
                {
                    key: entry[key]
                    for key in ("rule", "mechanism", "start", "end", "residues", "score", "regime")
                }
                for entry in supported[:top]
            ],
            "intermediates": result["intermediates"],
            "sources": [row["paper_id"] for row in result["sources"]],
        }
    return {
        "exposure": report["exposure"],
        "structure": report["structure"],
        "geometry_source": report.get("geometry_source"),
        "modules": modules,
        "chemical_prior": report["chemical_prior"],
    }
