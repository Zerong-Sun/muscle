"""Module M2: backbone cleavage and hydrolysis, scored per peptide bond.

No cited paper gives a rate that transfers to an arbitrary bond, so every rule carries
a declared ordinal band. The band order follows the published relative statements:
Asp-Pro above other Asp-X, Gly-Gly and Gly-Ser above Xaa-Ser, Xaa-Ser above Xaa-Thr.
"""

from .common import (
    CANONICAL,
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

CODE = "M2"
UNKNOWN = "X"


def _matches(match, left, right):
    if UNKNOWN in (left, right):
        return False
    return (match["left"] == "*" or left in match["left"]) and (
        match["right"] == "*" or right in match["right"]
    )


def _window_bonds(sequence, window):
    """Yield the 1-based start of every bond inside each occurrence of a window."""
    start = sequence.find(window)
    while start != -1:
        for offset in range(len(window) - 1):
            yield start + offset + 1
        start = sequence.find(window, start + 1)


def rule_sites(sequence, *, exposure=None, rule_ids=None):
    """List the bonds matched by the declared rules, applied or not.

    The sequence may contain `X`; a bond next to an unknown residue matches no rule.
    """
    if not isinstance(sequence, str) or not sequence or set(sequence) - CANONICAL - {UNKNOWN}:
        raise ValueError("Sequence must be a nonempty protein chain")
    exposure = normalize_exposure(exposure)
    model = load_model("m2_cleavage")
    rules = [rule for rule in model["rules"] if rule_ids is None or rule["id"] in rule_ids]
    return _sites(sequence, exposure, rules)


def _sites(sequence, exposure, rules):
    sites = []
    for rule in rules:
        regime = regime_status(rule["regime"], exposure)
        score = band_score(rule["band"])
        match = rule["match"]
        if "window" in match:
            positions = sorted(set(_window_bonds(sequence, match["window"])))
        else:
            positions = [
                index + 1
                for index in range(len(sequence) - 1)
                if _matches(match, sequence[index], sequence[index + 1])
            ]
        for position in positions:
            sites.append(
                site(
                    rule,
                    position=position,
                    end=position + 1,
                    score=score,
                    regime=regime,
                    residues=sequence[position - 1 : position + 1],
                )
            )
    sites.sort(key=lambda entry: (entry["start"], entry["rule"]))
    return sites


def score_sequence(sequence, *, exposure=None):
    """Score every peptide bond. A bond's position is that of its amino-side residue."""
    sequence = canonical_sequence(sequence)
    exposure = normalize_exposure(exposure)
    model = load_model("m2_cleavage")
    sites = _sites(sequence, exposure, model["rules"])
    scores = unit_scores(len(sequence) - 1, sites)
    protein = mean_score(scores)
    return ModuleResult(
        module=CODE,
        name=model["name"],
        unit=model["unit"],
        status=module_status(sites) if scores else "no_peptide_bonds",
        protein_score=protein,
        unit_scores=scores,
        sites=sites,
        sources=rule_sources(model),
        not_scored=list(model["not_scored"]),
        notes=["Protein score is the mean over all N-1 peptide bonds."],
    )
