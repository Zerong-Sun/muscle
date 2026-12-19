"""Retrospective aggregate diagnostics confined to two pinned public BLI panels.

No variant search, designed inputs, sample predictions or fitted parameters are exported.
"""

import json
import math
from collections import defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path
from statistics import fmean

import numpy as np
from mechanisms import MODULES, score_construct
from verify_dataset import verify

ROOT = Path(__file__).resolve().parents[2]
RELEASE = "908d2a1816761c47d1cbb30ac9e61c308cfd961b212ff63ef470f61e66923822"
PANELS = {"synthetic_tpr_ch1_affinity": 16, "synthetic_three_helix_haptoglobin_affinity": 42}
CODES = ("M1", "M2", "M3", "M4")
SCENARIOS = ("as_recorded", "nominal_ph_sensitivity")


def _ranks(x):
    """1-based midranks, including ties."""
    _, inverse, counts = np.unique(x, return_inverse=True, return_counts=True)
    return (np.cumsum(counts) - (counts - 1) / 2)[inverse]


def _pairs(y):
    if not np.isfinite(y).all():
        raise ValueError("Invalid outcome")
    i, j = np.triu_indices(len(y), k=1)
    keep = y[i] != y[j]
    i, j = i[keep], j[keep]
    return i, j, np.sign(y[j] - y[i])


def _metrics(x, y):
    """Count ties as half a success. A high score predicts low retention."""
    x, y = np.round(np.asarray(x, float), 12), np.asarray(y, float)
    if x.shape != y.shape or x.ndim != 1 or not np.isfinite(x).all():
        raise ValueError("Misaligned or nonfinite predictions")
    i, j, direction = _pairs(y)
    aligned = np.sign(x[i] - x[j]) * direction
    correct = int((aligned > 0).sum())
    tied = int((aligned == 0).sum())
    total = len(i)
    rho = None
    if total and np.ptp(x) > 0:
        rho = float(np.corrcoef(_ranks(x), _ranks(y))[0, 1])
    return dict(
        correct=correct,
        tied=tied,
        wrong=total - correct - tied,
        total=total,
        half_credit=(correct + tied / 2) / total if total else None,
        rho=rho,
    )


def _grid_diagnostic(train, truth, test, held):
    # Equal sum implies that distance to the uniform vector is ordered by squared norm.
    grid = sorted(
        (v for v in product(range(11), repeat=4) if sum(v) == 10),
        key=lambda v: (sum(a * a for a in v), v),
    )
    values = np.asarray(grid).T
    i, j, direction = _pairs(truth)
    if not len(i) or not np.isfinite(train).all() or not np.isfinite(test).all():
        raise ValueError("No training contrast or missing components")
    projections = np.round(train @ values / 10, 12)
    pairs = np.sign(projections[i] - projections[j]) * direction[:, None]
    votes = pairs.sum(axis=0)
    winner = int(np.argmax(votes))
    choices = []
    for row in range(len(train)):
        keep = (i != row) & (j != row)
        if np.any(keep):
            choices.append(int(np.argmax(pairs[keep].sum(axis=0))))
    # No held-out labels were consulted up to this point.
    projected_test = test @ values / 10
    result = _metrics(projected_test[:, winner], held)
    deleted = [_metrics(projected_test[:, k], held)["half_credit"] for k in choices]
    result["training_sensitivity"] = dict(
        grid_count=len(grid),
        tied_best=int(np.sum(votes == votes[winner])),
        train_half_credit=float(0.5 + votes[winner] / (2 * len(i))),
        deletions=len(deleted),
        selection_changes=sum(k != winner for k in choices),
        held_range=[min(deleted), max(deleted)] if deleted and None not in deleted else None,
    )
    return result


def _fixed(x, y, count, maximum):
    comparable = np.isfinite(x).all(axis=0)
    methods = {
        "constant": _metrics(np.zeros(len(y)), y),
        "simple_count": _metrics(count, y),
        "max": _metrics(maximum, y) if np.isfinite(maximum).all() else None,
    }
    for k, code in enumerate(CODES):
        methods[code] = _metrics(x[:, k], y) if comparable[k] else None
    for name in ["equal", "percentile", "other_panel", *("without_" + c for c in CODES)]:
        methods[name] = None
    if comparable.all():
        methods["equal"] = _metrics(x.mean(axis=1), y)
        ranks = np.column_stack([_ranks(np.round(col, 12)) for col in x.T])
        methods["percentile"] = _metrics(((ranks - 0.5) / len(y)).mean(axis=1), y)
        for k, code in enumerate(CODES):
            methods["without_" + code] = _metrics(np.delete(x, k, axis=1).mean(axis=1), y)
    return methods


def _panels(tables):
    chains = defaultdict(list)
    for row in tables["chains"]:
        chains[row["construct_id"]].append(row["sequence"])
    statuses = {r["construct_id"]: r["sequence_status"] for r in tables["constructs"]}
    exposures = {r["exposure_id"]: r for r in tables["exposures"]}
    seen, studies = set(), set()
    for family, n in PANELS.items():
        rows = [
            r
            for r in tables["observations"]
            if r["task_id"] == "bli_binding_response" and r["family_id"] == family
        ]
        protocols = {
            (r["study_id"], r["exposure_id"], r["readout_id"], r["denominator"]) for r in rows
        }
        if len(rows) != n or len(protocols) != 1 or len({r["construct_id"] for r in rows}) != n:
            raise ValueError("Historical panel membership changed")
        study, eid, _, _ = protocols.pop()
        e = exposures[eid]
        if study in studies or e["alkali"] != "NaOH" or e["ph"] or e["temperature_c"]:
            raise ValueError("Study overlap or exposure changed")
        studies.add(study)
        seqs = []
        for r in rows:
            cid = r["construct_id"]
            if (
                r["label_kind"] != "point"
                or r["unit"] != "percent"
                or r["duplicate_of"]
                or r["evidence_role"] != "direct"
                or r["redistribution"] != "reviewed"
                or r["candidate_status"] != "evidence_only"
                or statuses[cid] != "reference_only"
                or len(chains[cid]) != 1
                or not chains[cid][0]
                or chains[cid][0] in seen
            ):
                raise ValueError("Ineligible or repeated historical observation")
            seqs.append(chains[cid][0])
            seen.add(seqs[-1])
        yield family, np.array([float(r["value"]) for r in rows]), seqs, float(e["alkali_molar"])


def _scenario(panels, scenario):
    out, inputs = {}, {}
    for family, y, seqs, molar in panels:
        ph = None if scenario == "as_recorded" else 14 + math.log10(molar)
        prior = [
            score_construct(s, exposure={"ph": ph, "alkali": "sodium_hydroxide"}) for s in seqs
        ]
        x = np.array(
            [
                [
                    r["modules"][c]["protein_score"]
                    if r["chemical_prior"]["module_coverage"][c]
                    else None
                    for c in CODES
                ]
                for r in prior
            ],
            float,
        )
        maximum = np.array([r["chemical_prior"]["score"] for r in prior], float)
        if not np.allclose(maximum, np.nanmax(x, axis=1)):
            raise ValueError("Maximum not consistent with coverage")
        out[family] = dict(
            rows=len(y),
            covered=dict(zip(CODES, np.isfinite(x).sum(axis=0).tolist(), strict=True)),
            complete=int(np.isfinite(x).all(axis=1).sum()),
            methods=_fixed(x, y, [s.count("N") for s in seqs], maximum),
        )
        inputs[family] = (x, y)
    if all(entry["rows"] == entry["complete"] for entry in out.values()):
        for family, other in (tuple(PANELS), tuple(reversed(PANELS))):
            out[family]["methods"]["other_panel"] = _grid_diagnostic(
                *inputs[other], *inputs[family]
            )
    methods = [entry["methods"] for entry in out.values()]
    summary = {}
    for name in methods[0]:
        if any(not m[name] or m[name]["half_credit"] is None for m in methods):
            summary[name] = None
            continue
        rates = [m[name]["half_credit"] for m in methods]
        margins = [
            m[name]["half_credit"]
            - max(m[k]["half_credit"] for k in ("max", "simple_count", "constant"))
            for m in methods
        ]
        summary[name] = dict(
            macro=fmean(rates),
            worst=min(rates),
            worst_margin=min(margins),
            beats_controls_on_both=min(margins) > 0,
        )
    return dict(panels=out, summary=summary)


def run_audit(outputs: Path) -> dict:
    release = outputs / "alkaliprotein/release-v0.6.2"
    if sha256((release / "manifest.json").read_bytes()).hexdigest() != RELEASE:
        raise ValueError("Different release, review panel definitions")
    tables = verify(release)
    if len(tables) != 12 or len(tables["observations"]) != 3522 or tuple(MODULES) != CODES:
        raise ValueError("Unexpected tables or mechanism order")
    panels = list(_panels(tables))
    return dict(
        release_manifest_sha256=RELEASE,
        observations=len(tables["observations"]),
        status="retrospective_reference_chains_only",
        scenarios={s: _scenario(panels, s) for s in SCENARIOS},
    )


if __name__ == "__main__":
    print(json.dumps(run_audit(ROOT / "outputs"), allow_nan=False, indent=2))
