"""Rank Asn deamidation sites by the published pentapeptide and 3D coefficient model.

The pentapeptide half times were measured at pH 7.4, so a coefficient orders sites by
their intrinsic susceptibility. It is not a modified fraction under an alkaline exposure.
"""

import json
import math
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

MODEL_PATH = Path(__file__).resolve().parent / "validation" / "deamidation_coefficient_model.json"
PAYLOAD_FIELDS = (
    "estimated_half_life_days",
    "glycosylated_asn_half_life_days",
    "half_life_days",
    "structure_coefficients",
    "structure_observation_definitions",
    "structure_proportionality_factor",
)
# Published value limits. None marks a count without a stated maximum.
OBSERVATION_LIMITS = {
    "S1": 3,
    "S2": 3,
    "S3": 1,
    "S4": None,
    "S5": None,
    "S6": 2,
    "S7": 2,
    "S8": 1,
    "S9": None,
    "S10": 1,
    "S11": 5,
    "S12": 5,
}
# Terms of the form coefficient x observation. S4/S5 and S10–S12 are not.
PROPORTIONAL_OBSERVATIONS = frozenset({"S1", "S2", "S3", "S6", "S7", "S8", "S9"})


@lru_cache(maxsize=1)
def load_model():
    """Return the published model after checking the recorded payload digest."""
    document = json.loads(MODEL_PATH.read_text(encoding="utf-8"))
    payload = {field: document[field] for field in PAYLOAD_FIELDS}
    body = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    if sha256(body).hexdigest() != document["payload_sha256"]:
        raise ValueError("Deamidation model payload differs from its recorded digest")
    if sum(len(row) for row in payload["half_life_days"].values()) != 306:
        raise ValueError("Deamidation model must hold the published 306 pentapeptide rates")
    definitions = payload["structure_observation_definitions"]["observations"]
    if definitions.keys() != OBSERVATION_LIMITS.keys():
        raise ValueError("Transcribed definitions must cover exactly S1 through S12")
    return document


def observation_definitions():
    """Return the transcribed published wording for S1 through S12."""
    return load_model()["structure_observation_definitions"]["observations"]


def partial_exponent_sum(observations):
    """Sum only the observations that were actually made.

    `exponent_sum` needs all twelve values because the S10, S11 and S12 terms are
    written as a shortfall from a constant, so a missing value there would silently
    add retardation. The terms accepted here are proportional to the observation
    itself, so leaving one out adds nothing instead of inventing a count.
    """
    coefficients = load_model()["structure_coefficients"]
    if not isinstance(observations, dict) or not observations:
        raise ValueError("Supply at least one structure observation")
    unsupported = observations.keys() - PROPORTIONAL_OBSERVATIONS
    if unsupported:
        raise ValueError(f"{sorted(unsupported)} are not proportional observations")
    for name, value in observations.items():
        limit = OBSERVATION_LIMITS[name]
        if type(value) is not int or value < 0 or (limit is not None and value > limit):
            raise ValueError(f"{name} is outside its published range")
    helix = [name for name in ("S1", "S2", "S3") if observations.get(name, 0) > 0]
    if len(helix) > 1:
        raise ValueError("An Asn takes at most one of S1, S2 and S3")
    return math.fsum(coefficients[name] * value for name, value in observations.items())


def sequence_half_life(before, residue, after, *, glycosylated=False):
    """Return the pentapeptide half time in days for one Asn and its two neighbours."""
    model = load_model()
    if residue != "N":
        return None, "not_an_asparagine"
    if glycosylated:
        return model["glycosylated_asn_half_life_days"], "published_estimate"
    if after in model["estimated_half_life_days"]:
        return model["estimated_half_life_days"][after], "published_estimate"
    table = model["half_life_days"]
    if before not in table or after not in table[before]:
        return None, "sequence_context_outside_published_table"
    return table[before][after], "published_pentapeptide_rate"


def validate_observations(observations):
    """Require all twelve observations within their published ranges and exclusions."""
    if not isinstance(observations, dict) or observations.keys() != OBSERVATION_LIMITS.keys():
        raise ValueError("Structure observations must declare exactly S1 through S12")
    for name, limit in OBSERVATION_LIMITS.items():
        value = observations[name]
        if type(value) is not int or value < 0 or (limit is not None and value > limit):
            raise ValueError(f"{name} is outside its published range")
    if sum(observations[name] > 0 for name in ("S1", "S2", "S3")) > 1:
        raise ValueError("An Asn takes at most one of S1, S2 and S3")
    if observations["S5"] < 1:
        raise ValueError("S5 is at least one hydrogen bond by definition")


def exponent_sum(observations):
    c = load_model()["structure_coefficients"]
    s = observations
    return math.fsum(
        (
            c["S1"] * s["S1"],
            c["S2"] * s["S2"],
            c["S3"] * s["S3"],
            -c["S4_5"] * s["S4"] / s["S5"],
            c["S6"] * s["S6"],
            c["S7"] * s["S7"],
            c["S8"] * s["S8"],
            c["S9"] * s["S9"],
            c["S10"] * (1 - s["S10"]),
            c["S11"] * (5 - s["S11"]),
            c["S12"] * (5 - s["S12"]),
        )
    )


def deamidation_coefficient(before, residue, after, observations=None, *, glycosylated=False):
    """Return the published coefficient in days. A smaller value marks a more labile Asn."""
    half_life, basis = sequence_half_life(before, residue, after, glycosylated=glycosylated)
    result = {
        "pentapeptide": f"G{before}{residue}{after}G" if half_life is not None else None,
        "half_life_days": half_life,
        "half_life_basis": basis,
        "structure_observations": None,
        "structure_exponent_sum": None,
        "structure_retardation_factor": None,
        "deamidation_coefficient_days": None,
        "status": basis,
    }
    if half_life is None:
        return result
    if observations is None:
        return {**result, "status": "structure_observations_not_supplied"}
    validate_observations(observations)
    total = exponent_sum(observations)
    factor = math.exp(load_model()["structure_proportionality_factor"] * total)
    return {
        **result,
        "structure_observations": {name: observations[name] for name in OBSERVATION_LIMITS},
        "structure_exponent_sum": total,
        "structure_retardation_factor": factor,
        "deamidation_coefficient_days": 0.01 * half_life * factor,
        "status": "sequence_rate_and_structure_observations",
    }
