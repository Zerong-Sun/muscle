"""Module M4: crosslinking and oxidation, scored per residue.

A crosslink is an addition to a dehydroalanine-type intermediate, so a nucleophile
only scores when M3 reports such an intermediate on the same chain. M4 reads the M3
intermediates, never the M3 scores. Oxidation under alkali is a concomitant reaction
and only scores when the exposure declares an oxidant.
"""

from .common import (
    ModuleResult,
    band_score,
    canonical_sequence,
    load_model,
    mean_score,
    module_status,
    normalize_exposure,
    regime_status,
    rule_sources,
    site,
    unit_scores,
)

CODE = "M4"
DEPENDS = "depends_on_m3_intermediate"


def score_sequence(sequence, *, exposure=None, intermediates=()):
    sequence = canonical_sequence(sequence)
    exposure = normalize_exposure(exposure)
    model = load_model("m4_crosslink_oxidation")
    acceptors = sorted(
        {row["position"] for row in intermediates if row["kind"] in model["acceptor_intermediates"]}
    )
    sites = []
    for rule in model["rules"]:
        regime = regime_status(rule["regime"], exposure)
        needs_acceptor = rule["match"].get("requires_intermediate", False)
        for position, residue in enumerate(sequence, 1):
            if residue not in rule["match"]["residues"]:
                continue
            extra = {}
            row_regime = regime
            if needs_acceptor:
                partners = [other for other in acceptors if other != position]
                extra["acceptor_positions"] = partners
                if not partners:
                    row_regime = DEPENDS
            sites.append(
                site(
                    rule,
                    position=position,
                    score=band_score(rule["band"]),
                    regime=row_regime,
                    residues=residue,
                    **extra,
                )
            )
    sites.sort(key=lambda entry: (entry["start"], entry["rule"]))
    scores = unit_scores(len(sequence), sites)
    return ModuleResult(
        module=CODE,
        name=model["name"],
        unit=model["unit"],
        status=module_status(sites),
        protein_score=mean_score(scores),
        unit_scores=scores,
        sites=sites,
        sources=rule_sources(model),
        not_scored=list(model["not_scored"]),
        notes=[
            "Crosslink nucleophiles need an M3 dehydroalanine-type intermediate on the chain.",
            "Oxidation is a concomitant reaction under alkali, not the hydroxide pathway.",
        ],
    )
