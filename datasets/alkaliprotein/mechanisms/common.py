"""Shared pieces of the four alkali mechanism modules.

Every module scores its own units on the open 0–10 alkali-lability scale, where a
higher score is less stable. A unit without an applicable rule sits on the same slow
floor that M1 uses. Ordinal bands are declared once and are an order, not a rate.
"""

import copy
import csv
import json
import math
from dataclasses import asdict, dataclass, field
from functools import cache, lru_cache
from hashlib import sha256
from pathlib import Path

from alkali_lability_score import UNSPECIFIED_DAYS, UNSTABLE_END, lability_score

ROOT = Path(__file__).resolve().parents[1]
MODEL_DIR = ROOT / "validation" / "mechanisms"
CATALOG = ROOT / "mechanism_library" / "catalog.csv"
CANONICAL = frozenset("ACDEFGHIKLMNPQRSTVWY")
AMMONIA_ALIASES = frozenset({"ammonia", "ammonium hydroxide", "nh3", "nh4oh"})
WITHIN = "within_published_regime"
OUTSIDE = "outside_published_regime"
UNSPECIFIED = "exposure_unspecified"
EXTRAPOLATED = "extrapolated_above_measured_ph"
REQUIRES_EXPOSURE = "requires_declared_exposure"
APPLIED = frozenset({WITHIN, UNSPECIFIED, EXTRAPOLATED})
BASELINE_SCORE = lability_score(UNSPECIFIED_DAYS)


@dataclass
class ModuleResult:
    """One mechanism module's verdict on one chain.

    `sites` lists every rule match, applied or not. `unit_scores` holds one score per
    residue or peptide bond, with the slow floor wherever nothing applied, and
    `protein_score` is their mean. Scores of different modules are never added.
    """

    module: str
    name: str
    unit: str
    status: str
    protein_score: float | None
    unit_scores: list
    sites: list
    sources: list
    intermediates: list = field(default_factory=list)
    not_scored: list = field(default_factory=list)
    notes: list = field(default_factory=list)

    def to_dict(self):
        return asdict(self)


def canonical_sequence(sequence):
    if not isinstance(sequence, str) or not sequence or set(sequence) - CANONICAL:
        raise ValueError("Sequence must be a nonempty canonical protein chain")
    return sequence


@lru_cache(maxsize=1)
def catalog():
    """Return the mechanism-library catalog keyed by paper_id."""
    with CATALOG.open(encoding="utf-8", newline="") as handle:
        return {row["paper_id"]: row for row in csv.DictReader(handle)}


def describe_sources(paper_ids):
    """Attach DOI, reading depth and label type from the catalog to cited papers."""
    entries = catalog()
    described = []
    for paper_id in paper_ids:
        if paper_id not in entries:
            raise ValueError(f"{paper_id} is not in the mechanism-library catalog")
        row = entries[paper_id]
        described.append(
            {
                "paper_id": paper_id,
                "doi": row["doi"],
                "content_basis": row["content_basis"],
                "label_type": row["label_type"],
            }
        )
    return described


def payload_digest(payload):
    body = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return sha256(body).hexdigest()


def load_model(name):
    """Return a private copy of one declared rule file."""
    return copy.deepcopy(_verified_model(name))


@cache
def _verified_model(name):
    """Load one declared rule file after checking its digest and cited papers."""
    document = json.loads((MODEL_DIR / f"{name}.json").read_text(encoding="utf-8"))
    payload = document["payload"]
    if payload_digest(payload) != document["payload_sha256"]:
        raise ValueError(f"{name} payload differs from its recorded digest")
    cited = set(payload.get("sources", []))
    cited.update(payload.get("regime", {}).get("sources", []))
    for rule in payload.get("rules", []):
        cited.update(rule["sources"])
        if not rule["sources"] and not rule.get("external_sources"):
            raise ValueError(f"{name} rule {rule['id']} cites nothing")
        if "band" in rule and rule["band"] not in bands():
            raise ValueError(f"{name} rule {rule['id']} names an undeclared band")
        if not {"band", "rate_per_h_by_ph", "rate_lower_bound_per_h"} & rule.keys():
            raise ValueError(f"{name} rule {rule['id']} has neither a band nor a rate")
    for row in payload.get("not_scored", []):
        cited.update(row["sources"])
    describe_sources(sorted(cited))
    return payload


@lru_cache(maxsize=1)
def bands():
    document = json.loads((MODEL_DIR / "ordinal_bands.json").read_text(encoding="utf-8"))
    if payload_digest(document["payload"]) != document["payload_sha256"]:
        raise ValueError("ordinal_bands payload differs from its recorded digest")
    values = document["payload"]["bands"]
    if not all(BASELINE_SCORE < value < UNSTABLE_END for value in values.values()):
        raise ValueError("Ordinal bands must sit between the slow floor and the open end")
    return values


def band_score(name):
    return bands()[name]


def _finite(value, label):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{label} must be a finite number")
    return float(value)


def normalize_exposure(exposure=None):
    """Return pH, temperature, alkali and oxidant with missing values kept as None."""
    if exposure is None:
        exposure = {}
    if not isinstance(exposure, dict):
        raise ValueError("Exposure must be an object")
    unknown = exposure.keys() - {"ph", "temperature_c", "alkali", "oxidant_present"}
    if unknown:
        raise ValueError(f"Unknown exposure fields: {', '.join(sorted(unknown))}")
    ph = exposure.get("ph")
    temperature = exposure.get("temperature_c")
    alkali = exposure.get("alkali")
    oxidant = exposure.get("oxidant_present")
    if ph is not None:
        ph = _finite(ph, "exposure.ph")
        if not 0 <= ph <= 14.5:
            raise ValueError("exposure.ph must lie between 0 and 14.5")
    if temperature is not None:
        temperature = _finite(temperature, "exposure.temperature_c")
    if alkali is not None:
        if not isinstance(alkali, str):
            raise ValueError("exposure.alkali must be text")
        alkali = alkali.strip().casefold() or None
        if alkali in AMMONIA_ALIASES:
            alkali = "ammonia"
    if oxidant is not None and type(oxidant) is not bool:
        raise ValueError("exposure.oxidant_present must be true or false")
    return {"ph": ph, "temperature_c": temperature, "alkali": alkali, "oxidant_present": oxidant}


def regime_status(regime, exposure):
    """Say whether a rule applies under this exposure.

    A bound that the exposure does not state keeps the rule off, because rules for
    acid and for alkali would otherwise fire together. `applies_when_unspecified`
    names the fields a rule may leave open (true for all of them); such a rule is used
    and flagged as unspecified. A base-catalysed route measured up to some pH keeps
    applying above it when the rule says so, flagged as an extrapolation.
    """
    failed = extrapolated = False
    unknown = set()
    ph = exposure["ph"]
    for bound in ("ph_min", "ph_max", "ph_values"):
        if bound not in regime:
            continue
        if ph is None:
            unknown.add("ph")
        elif bound == "ph_min" and ph < regime[bound]:
            failed = True
        elif bound == "ph_max" and ph > regime[bound]:
            if regime.get("extrapolate_above_ph_max"):
                extrapolated = True
            else:
                failed = True
        elif bound == "ph_values" and not any(math.isclose(ph, v) for v in regime[bound]):
            failed = True
    if "temperature_c_values" in regime:
        temperature = exposure["temperature_c"]
        if temperature is None:
            unknown.add("temperature_c")
        elif not any(math.isclose(temperature, v) for v in regime["temperature_c_values"]):
            failed = True
    if "alkali" in regime:
        if exposure["alkali"] is None:
            unknown.add("alkali")
        elif exposure["alkali"] != regime["alkali"]:
            failed = True
    if regime.get("oxidant_required"):
        if exposure["oxidant_present"] is None:
            unknown.add("oxidant_present")
        elif not exposure["oxidant_present"]:
            failed = True
    if failed:
        return OUTSIDE
    if unknown:
        tolerated = regime.get("applies_when_unspecified", False)
        if tolerated is True or (isinstance(tolerated, list) and unknown <= set(tolerated)):
            return UNSPECIFIED
        return REQUIRES_EXPOSURE
    return EXTRAPOLATED if extrapolated else WITHIN


def site(rule, *, position, end=None, score, regime, residues, **extra):
    """Build one site entry. `score` is None when the rule did not apply."""
    applied = regime in APPLIED
    return {
        "rule": rule["id"],
        "mechanism": rule["mechanism"],
        "start": position,
        "end": position if end is None else end,
        "residues": residues,
        "regime": regime,
        "applied": applied,
        "score": score if applied else None,
        "band": rule.get("band"),
        "applied_gate": rule["regime"].get("applied_gate", False),
        "sources": list(rule["sources"]),
        "external_sources": list(rule.get("external_sources", [])),
        **extra,
    }


def unit_scores(count, sites, offset=1):
    """Take the highest applied score per unit; units without one keep the floor."""
    scores = [BASELINE_SCORE] * count
    for entry in sites:
        if entry["score"] is None:
            continue
        index = entry["start"] - offset
        scores[index] = max(scores[index], entry["score"])
    return scores


def mean_score(scores):
    if not scores:
        return None
    if any(not 0 < value < UNSTABLE_END for value in scores):
        raise ValueError("Unit scores must stay inside the open interval")
    score = math.fsum(scores) / len(scores)
    if not 0 < score < UNSTABLE_END:
        raise ValueError("Protein score left the open interval")
    return score


def rule_sources(payload):
    cited = []
    for paper_id in payload.get("sources", []):
        cited.append(paper_id)
    for rule in payload.get("rules", []):
        cited.extend(rule["sources"])
    return describe_sources(sorted(set(cited)))


def module_status(sites):
    if any(entry["applied"] for entry in sites):
        return "scored"
    if sites:
        return "no_rule_applies_under_this_exposure"
    return "no_matching_units"
