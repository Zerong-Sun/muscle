"""Module M1: deamidation and isomerization at Asn, Gln and Asp.

The residue scores are the existing alkali-lability score. This module only draws the
module boundary around it: which residues count, the pH span where the succinimide
pathway was measured, and the evidence attached to every site. With coordinates it
adds the Robinson helix and hydrogen-bond retardation the literature comparison uses.
"""

from alkali_lability_score import protein_lability, score_chain

from .common import (
    APPLIED,
    BASELINE_SCORE,
    ModuleResult,
    canonical_sequence,
    describe_sources,
    load_model,
    mean_score,
    module_status,
    normalize_exposure,
    regime_status,
)

CODE = "M1"


def structure_geometry(chain, sequence):
    """Attack geometry plus protection for every Asn the coordinates resolve."""
    from alkali_lability_score import geometry_from_chain
    from alkali_structure_protection import chain_protection

    geometry = geometry_from_chain(chain, sequence)
    for position, entry in chain_protection(chain, sequence).items():
        row = geometry.setdefault(position, {})
        row["retardation_factor"] = entry["retardation_factor"]
        row["successor_nitrogen_bonded"] = entry["successor_nitrogen_bonded"]
    return geometry


def score_sequence(sequence, *, exposure=None, geometry=None):
    """Score Asn, Gln and Asp. Below pH 5 they fall back to the slow floor."""
    sequence = canonical_sequence(sequence)
    exposure = normalize_exposure(exposure)
    model = load_model("m1_deamidation")
    scored = score_chain(sequence, geometry)
    field = "structure_score" if geometry else "sequence_score"
    regime = regime_status(model["regime"], exposure)
    rule = {
        "id": "robinson_pentapeptide",
        "mechanism": "succinimide_deamidation_or_isomerization",
        "sources": list(model["sources"]),
        "regime": model["regime"],
    }
    sites = []
    for row in scored["residues"]:
        if row["residue"] not in model["residues"]:
            continue
        applied = regime in APPLIED
        sites.append(
            {
                "rule": rule["id"],
                "mechanism": rule["mechanism"],
                "start": row["position"],
                "end": row["position"],
                "residues": row["residue"],
                "regime": regime,
                "applied": applied,
                "score": row[field] if applied else None,
                "band": None,
                "applied_gate": False,
                "sources": list(rule["sources"]),
                "external_sources": [],
                "half_life_days": row["half_life_days"],
                "basis": row["basis"],
                "sequence_score": row["sequence_score"],
                "structure_score": row["structure_score"] if geometry else None,
            }
        )
    if regime in APPLIED:
        scores = [row[field] for row in scored["residues"]]
        protein = protein_lability(scored, field=field)["protein_score"]
    else:
        scores = [BASELINE_SCORE] * len(sequence)
        protein = mean_score(scores)
    reference = model["stepwise_reference"]
    return ModuleResult(
        module=CODE,
        name=model["name"],
        unit=model["unit"],
        status=module_status(sites),
        protein_score=protein,
        unit_scores=scores,
        sites=sites,
        sources=describe_sources(sorted({*model["sources"], *model["regime"]["sources"]})),
        notes=[
            *(row["text"] for row in model["assumptions"]),
            f"Score field: {field}.",
            f"{reference['paper_id']} stepwise half-lives are a reference, not a score input.",
        ],
    )
