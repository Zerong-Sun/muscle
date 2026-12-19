"""Aggregate-only rank diagnostics on the two fixed, historical public BLI panels."""

import json
import math
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import audit_aggregation as archive
import numpy as np

MODULES = archive.CODES
CONTROLS = ("simple_count", "max")
STATES = ("wrong", "tied", "correct")


def _rho(a, b):
    """Spearman with the historical comparison precision and midranks."""
    a, b = np.round(a, 12), np.round(b, 12)
    if len(a) < 2 or not np.ptp(a) or not np.ptp(b):
        return None
    return float(np.corrcoef(archive._ranks(a), archive._ranks(b))[0, 1])


def _predictions(x, count, maximum):
    """Reproduce fixed summaries only. Missing columns preclude all four-way contrasts."""
    present = np.isfinite(x).all(axis=0)
    result = {"simple_count": count, "max": maximum}
    for k, code in enumerate(MODULES):
        result[code] = x[:, k] if present[k] else None
        result["without_" + code] = None
    result.update(equal=None, percentile=None)
    if present.all():
        result["equal"] = x.mean(axis=1)
        ranks = np.stack([archive._ranks(np.round(col, 12)) for col in x.T])
        result["percentile"] = ((ranks - 0.5) / len(count)).mean(axis=0)
        for k, code in enumerate(MODULES):
            result["without_" + code] = np.delete(x, k, axis=1).mean(axis=1)
    return {key: None if v is None else np.round(v, 12) for key, v in result.items()}


def _counts(signs):
    correct, tied = int((signs > 0).sum()), int((signs == 0).sum())
    n = len(signs)
    return dict(
        total=n,
        correct=correct,
        tied=tied,
        wrong=n - correct - tied,
        half_credit=(correct + 0.5 * tied) / n if n else None,
    )


def _transition(before, after):
    """Keep all nine baseline-to-method transitions, including gains/losses via ties."""
    cells = {
        f"{old}_to_{new}": int(((before == a) & (after == b)).sum())
        for a, old in enumerate(STATES, -1)
        for b, new in enumerate(STATES, -1)
    }
    if sum(cells.values()) != len(before):
        raise ValueError("Invalid transition states")
    cells["delta_half_credit"] = float((after - before).mean() / 2) if len(before) else None
    return cells


def _range(values):
    supported = [v for v in values if v is not None]
    return [min(supported), max(supported)] if supported else None


def _deletions(x, y, count, maximum):
    # Recompute all midranks in each reduced batch. No refit or label-based selection.
    result = []
    for k in range(len(y)):
        mask = np.arange(len(y)) != k
        scores = _predictions(x[mask], count[mask], maximum[mask])
        result.append(
            {key: archive._metrics(v, y[mask]) for key, v in scores.items() if v is not None}
        )
    return result


def _delta_range(deletions, method, baseline):
    return _range(
        row[method]["half_credit"] - row[baseline]["half_credit"]
        for row in deletions
        if row[method]["half_credit"] is not None and row[baseline]["half_credit"] is not None
    )


def _gap_curve(gaps, signs):
    """Include every distinct exclusion threshold from all unequal pairs to no pairs."""
    curve = []
    for threshold in np.unique(np.append(gaps, 0.0)):
        keep = gaps > threshold
        n = int(keep.sum())
        curve.append(
            dict(
                exclude_through_pp=float(threshold),
                retained_pairs=n,
                retained_share=n / len(gaps) if len(gaps) else None,
                half_credit={
                    k: _counts(v[keep])["half_credit"] if v is not None else None
                    for k, v in signs.items()
                },
            )
        )
    return curve


def _matching(y, composition, count, i, j, signs):
    lengths = composition.sum(axis=1)
    same_count = count[i] == count[j]
    same_length = lengths[i] == lengths[j]
    masks = {
        "same_length": same_length,
        "same_count": same_count,
        "same_length_and_count": same_length & same_count,
        "same_composition": np.all(composition[i] == composition[j], axis=1),
        "same_fractions": np.all(
            composition[i] * lengths[j, None] == composition[j] * lengths[i, None], axis=1
        ),
    }
    return dict(
        distinct_lengths=len(np.unique(lengths)),
        distinct_compositions=len(np.unique(composition, axis=0)),
        length_retention_rho=_rho(lengths, y),
        count_length_rho=_rho(count, lengths),
        **{
            key: dict(
                pairs=int(mask.sum()),
                methods={
                    name: _counts(v[mask]) if v is not None and mask.any() else None
                    for name, v in signs.items()
                },
            )
            for key, mask in masks.items()
        },
    )


def _panel(x, y, composition, count, maximum):
    """x contains four original scores per row, NaN for uncovered modules."""
    if (
        x.shape != (len(y), 4)
        or len(composition) != len(y)
        or not np.isfinite(maximum).all()
        or not np.isfinite(x).any(axis=1).all()
        or not np.allclose(np.nanmax(x, axis=1), maximum, rtol=0, atol=1e-12)
    ):
        raise ValueError("Inconsistent coverage or panel membership")
    i, j, direction = archive._pairs(y)
    if not len(i):
        raise ValueError("No measured contrast")
    scores = _predictions(x, count, maximum)
    signs = {
        name: np.sign(v[i] - v[j]) * direction if v is not None else None
        for name, v in scores.items()
    }
    lengths = composition.sum(axis=1)
    fractions = composition / lengths[:, None]
    distances = 0.5 * np.abs(fractions[i] - fractions[j]).sum(axis=1)
    gaps = np.round(np.abs(y[i] - y[j]), 12)
    if np.any(gaps <= 0):
        raise ValueError("Measured gaps below comparison precision")
    reference = archive._fixed(x, y, count, maximum)
    deletions = _deletions(x, y, count, maximum)
    methods = {}
    for name, v in scores.items():
        if v is None:
            if reference[name] is not None:
                raise ValueError("Unexpectedly missing method")
            methods[name] = None
            continue
        stats = _counts(signs[name])
        stats["rho"] = _rho(v, y)
        if stats != reference[name]:
            raise ValueError("Fixed-method replay mismatch")
        # The tau-b denominator includes outcome ties when the risk scores differ.
        denom = math.sqrt(len(i) * np.count_nonzero(np.triu(v[:, None] != v, 1)))
        stats.update(
            tau_b_retention_aligned=(stats["correct"] - stats["wrong"]) / denom if denom else None,
            length_rho=_rho(v, lengths),
            count_rho=_rho(v, count),
            composition_distance_rho=_rho(np.abs(v[i] - v[j]), distances),
            vs={k: _transition(signs[k], signs[name]) for k in CONTROLS},
            loo=dict(
                deletions=len(deletions),
                defined_half_credit=sum(row[name]["half_credit"] is not None for row in deletions),
                defined_rho=sum(row[name]["rho"] is not None for row in deletions),
                half_credit_range=_range(row[name]["half_credit"] for row in deletions),
                rho_range=_range(row[name]["rho"] for row in deletions),
                delta_range={k: _delta_range(deletions, name, k) for k in CONTROLS},
            ),
        )
        methods[name] = stats
    ablation = {}
    for code in MODULES:
        removed = "without_" + code
        if methods["equal"] is None:
            ablation[code] = None
            continue
        others = [m for m in MODULES if m != code]
        matched = np.all([scores[m][i] == scores[m][j] for m in others], axis=0)
        ablation[code] = dict(
            **_transition(signs["equal"], signs[removed]),
            loo_delta_range=_delta_range(deletions, removed, "equal"),
            same_other_three=_counts(signs[code][matched]),
        )
    return dict(
        rows=len(y),
        pairs=len(i),
        measured_ties=math.comb(len(y), 2) - len(i),
        covered=dict(zip(MODULES, np.isfinite(x).sum(axis=0).tolist(), strict=True)),
        module_spearman={
            a + "_" + b: _rho(scores[a], scores[b])
            if scores[a] is not None and scores[b] is not None
            else None
            for a, b in combinations(MODULES, 2)
        },
        matching=_matching(y, composition, count, i, j, signs),
        gap_composition_distance_rho=_rho(gaps, distances),
        methods=methods,
        equal_ablation=ablation,
        gap_curve=_gap_curve(gaps, signs),
    )


def run_audit(outputs: Path) -> dict:
    release = outputs / "alkaliprotein/release-v0.6.2"
    if sha256((release / "manifest.json").read_bytes()).hexdigest() != archive.RELEASE:
        raise ValueError("Different release")
    tables = archive.verify(release)
    if (
        len(tables) != 12
        or len(tables["observations"]) != 3522
        or tuple(archive.MODULES) != MODULES
    ):
        raise ValueError("Unexpected historical inputs")
    panels = list(archive._panels(tables))
    scenarios = {}
    for scene in archive.SCENARIOS:
        results = {}
        for family, y, seqs, molar in panels:
            exposure = {"alkali": "sodium_hydroxide", "ph": None}
            if scene == "nominal_ph_sensitivity":
                exposure["ph"] = 14 + math.log10(molar)
            reports = [archive.score_construct(s, exposure=exposure) for s in seqs]
            x = np.array(
                [
                    [
                        r["modules"][c]["protein_score"]
                        if r["chemical_prior"]["module_coverage"][c]
                        else np.nan
                        for c in MODULES
                    ]
                    for r in reports
                ]
            )
            maximum = np.array([r["chemical_prior"]["score"] for r in reports], float)
            symbols = sorted(set("".join(seqs)))
            composition = np.array([[s.count(a) for a in symbols] for s in seqs])
            count = np.array([s.count("N") for s in seqs])
            results[family] = _panel(x, y, composition, count, maximum)
        scenarios[scene] = {"panels": results}
    return dict(
        release_manifest_sha256=archive.RELEASE,
        status="retrospective_reference_chains_only",
        scope=(
            "Unequal outcomes only for pairs. Score ties at 12 decimals receive half credit. "
            "Composition distance is total variation between fractional compositions. "
            "Ablation changes are omission minus equal mean. Same-other-three pairs match "
            "rounded scores only. Shared samples, composition and coupled rules preclude "
            "interpreting correlations or ablations as independent causal contributions. "
            "Deletion and gap sweeps describe sensitivity, without fitting or selecting cutoffs."
        ),
        scenarios=scenarios,
    )


if __name__ == "__main__":
    print(json.dumps(run_audit(archive.ROOT / "outputs"), allow_nan=False, indent=2))
