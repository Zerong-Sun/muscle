"""Module M3: beta-elimination and racemization, scored per residue.

Cystine at 100 C uses the Volkin and Klibanov first-order rates at the two transcribed
pH points. Every other rule is an ordinal band. Applied elimination rules hand their
dehydroalanine or persulfide to module M4; a rule outside its regime hands over
nothing. Asn and Asp racemization shares the M1 succinimide and is flagged, without
copying the M1 half-life.
"""

import math

from alkali_lability_score import lability_score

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

CODE = "M3"
THIOL_STATES = frozenset({"disulfide", "free", "unknown"})
MODIFICATIONS = frozenset({"phospho", "glyco"})


def thiol_states(sequence, disulfides=None, interchain=()):
    """Return a state per Cys position from declared disulfide pairs.

    `disulfides=None` means nothing is known, so every Cys is `unknown`. An empty
    collection means the caller checked and found no disulfide, so every Cys is free.
    `interchain` lists Cys positions bonded to another chain; they count as cystine.
    """
    cysteines = [index + 1 for index, residue in enumerate(sequence) if residue == "C"]
    for position in interchain:
        if type(position) is not int or not 1 <= position <= len(sequence):
            raise ValueError(f"Disulfide position {position} is outside the chain")
        if sequence[position - 1] != "C":
            raise ValueError(f"Disulfide position {position} is not Cys")
    if disulfides is None:
        states = {position: "unknown" for position in cysteines}
        states.update(dict.fromkeys(interchain, "disulfide"))
        return states
    bonded = set(interchain)
    for pair in disulfides:
        first, second = pair
        for position in (first, second):
            if type(position) is not int or not 1 <= position <= len(sequence):
                raise ValueError(f"Disulfide position {position} is outside the chain")
            if sequence[position - 1] != "C":
                raise ValueError(f"Disulfide position {position} is not Cys")
        if first == second:
            raise ValueError("A disulfide needs two different Cys residues")
        bonded.update((first, second))
    return {position: "disulfide" if position in bonded else "free" for position in cysteines}


def validate_modifications(sequence, modifications=None):
    modifications = modifications or {}
    for position, kind in modifications.items():
        if type(position) is not int or not 1 <= position <= len(sequence):
            raise ValueError(f"Modification position {position} is outside the chain")
        if sequence[position - 1] not in "ST":
            raise ValueError(f"Modification at {position} is not on Ser or Thr")
        if kind not in MODIFICATIONS:
            raise ValueError(f"Modification {kind!r} is not phospho or glyco")
    return dict(modifications)


def _matches(match, sequence, position, states, modifications):
    residue = sequence[position - 1]
    if residue not in match["residues"]:
        return False
    if "thiol_state" in match and states.get(position) != match["thiol_state"]:
        return False
    if "modification" in match and modifications.get(position) not in match["modification"]:
        return False
    if "next" in match:
        if position >= len(sequence) or sequence[position] not in match["next"]:
            return False
    return True


def _rule_score(rule, exposure):
    """Return the score and, for a Volkin rate point, the half-life behind it."""
    if "rate_lower_bound_per_h" in rule:
        hours = math.log(2) / rule["rate_lower_bound_per_h"]["rate"]
        return lability_score(hours / 24), hours
    if "rate_per_h_by_ph" not in rule:
        return band_score(rule["band"]), None
    ph = exposure["ph"]
    for key, rate in rule["rate_per_h_by_ph"].items():
        if ph is not None and math.isclose(ph, float(key)):
            hours = math.log(2) / rate
            return lability_score(hours / 24), hours
    return None, None


def score_sequence(
    sequence, *, exposure=None, disulfides=None, modifications=None, interchain_disulfides=()
):
    sequence = canonical_sequence(sequence)
    exposure = normalize_exposure(exposure)
    model = load_model("m3_elimination")
    states = thiol_states(sequence, disulfides, interchain_disulfides)
    interchain = set(interchain_disulfides)
    modifications = validate_modifications(sequence, modifications)
    sites, intermediates = [], []
    for rule in model["rules"]:
        regime = regime_status(rule["regime"], exposure)
        score, hours = _rule_score(rule, exposure)
        for position in range(1, len(sequence) + 1):
            if not _matches(rule["match"], sequence, position, states, modifications):
                continue
            residue = sequence[position - 1]
            extra = {}
            if residue == "C":
                extra["thiol_state"] = states[position]
                extra["interchain_disulfide"] = position in interchain
            if position in modifications:
                extra["modification"] = modifications[position]
            if hours is not None:
                extra["half_life_hours"] = hours
                extra["half_life_kind"] = (
                    "upper_bound" if "rate_lower_bound_per_h" in rule else "point"
                )
            if "couples_with" in rule:
                extra["couples_with"] = rule["couples_with"]
            entry = site(
                rule, position=position, score=score, regime=regime, residues=residue, **extra
            )
            sites.append(entry)
            if entry["applied"]:
                for kind in rule["intermediates"].get(residue, []):
                    intermediates.append({"position": position, "kind": kind, "rule": rule["id"]})
    sites.sort(key=lambda entry: (entry["start"], entry["rule"]))
    unique = {(row["position"], row["kind"]): row for row in intermediates}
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
        intermediates=sorted(unique.values(), key=lambda row: (row["position"], row["kind"])),
        not_scored=list(model["not_scored"]),
        notes=[
            "Cys without coordinates or declared disulfides is treated as thiol state unknown.",
        ],
    )
