"""Compare single-site hypotheses on the disclosed synthetic TPR window only."""

import csv
import json
from hashlib import sha256
from math import isclose
from statistics import median

import numpy as np
from ch1_stage2_template import TEMPLATES, WORK, read_panel
from mechanisms import score_construct

ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
WINDOW = range(5, 110)
MODULES = ("M1", "M2", "M3", "M4")
SCENARIOS = {
    "recorded_unknown_ph": {"alkali": "NaOH"},
    "nominal_0p1m": {"ph": 13, "alkali": "NaOH"},
    "caption_1m_sensitivity": {"ph": 14, "alkali": "NaOH"},
}


def summarize(sequence, exposure):
    report = score_construct(sequence, exposure=exposure)
    coverage = report["chemical_prior"]["module_coverage"]
    return {
        m: {
            "mean": report["modules"][m]["protein_score"] if coverage[m] else None,
            "coverage": coverage[m],
        }
        for m in MODULES
    }


def read_mpnn(parent):
    models = {}
    hashes = {}
    for name in (*TEMPLATES, *(f"{t}_alt010" for t in TEMPLATES)):
        template = name.split("_")[0]
        file = WORK / f"mpnn_{name}/conditional_probs_only/{template}_tpr_projection.npz"
        with np.load(file, allow_pickle=False) as d:
            scores = d["log_p"]
            labels = "".join(ALPHABET[i] for i in d["S"])
            if (
                labels != parent[4:109]
                or not np.all(d["mask"] == 1)
                or not np.all(d["design_mask"] == 1)
                or scores.shape != (8, 105, 21)
                or not np.isfinite(scores).all()
                or not np.allclose(np.exp(scores).sum(axis=2), 1, atol=3e-6)
            ):
                raise ValueError("Unverified ProteinMPNN scope or scores")
        models[name] = scores
        hashes[name] = sha256(file.read_bytes()).hexdigest()
    return models, hashes


def screen():
    parent, panel = read_panel()
    models, hashes = read_mpnn(parent)
    base = {k: summarize(parent, v) for k, v in SCENARIOS.items()}
    historical = [
        {
            "id": r["construct_id"],
            "endpoint": r["endpoint"],
            "reported_retention_pct": r["reported_retention_pct"],
            "length": len(r["sequence"]),
            "scopes": {k: summarize(r["sequence"], v) for k, v in SCENARIOS.items()},
        }
        for r in panel
    ]
    variants = []
    for pos in WINDOW:
        old = parent[pos - 1]
        for new in ALPHABET[:-1]:
            if new == old:
                continue
            seq = parent[: pos - 1] + new + parent[pos:]
            entry = {"change": f"{old}{pos}{new}", "position": pos, "parent": old, "alt": new}
            passed = []
            for name, condition in SCENARIOS.items():
                stat = summarize(seq, condition)
                shifts = {}
                for m in MODULES:
                    start, after = base[name][m]["mean"], stat[m]["mean"]
                    delta = after - start if after is not None and start is not None else None
                    shifts[m] = delta
                    entry[f"{name}_{m}_delta"] = delta
                    entry[f"{name}_{m}_coverage"] = stat[m]["coverage"]
                    if start is None and after is not None:
                        passed.append(False)
                supported = [d for d in shifts.values() if d is not None]
                passed.append(
                    len(supported) == sum(x["mean"] is not None for x in base[name].values())
                    and all(d <= 1e-10 for d in supported)
                )
            for t, prob in models.items():
                delta = (
                    prob[:, pos - 5, ALPHABET.index(new)] - prob[:, pos - 5, ALPHABET.index(old)]
                )
                entry[f"{t}_log_odds"] = median(delta.tolist())
                entry[f"{t}_positive_passes"] = int(np.count_nonzero(delta > 0))
            entry["chemistry_pass"] = all(passed) and entry["nominal_0p1m_M1_delta"] < -1e-10
            entry["positive_on_both_backbones"] = all(entry[f"{t}_log_odds"] > 0 for t in TEMPLATES)
            entry["positive_on_both_checkpoints_and_backbones"] = all(
                entry[f"{m}_log_odds"] > 0 for m in models
            )
            variants.append(entry)
    if len(variants) != 105 * 19 or len({v["change"] for v in variants}) != len(variants):
        raise ValueError("Incomplete variant check")
    eligible = [
        v
        for v in variants
        if v["chemistry_pass"] and v["positive_on_both_checkpoints_and_backbones"]
    ]
    rank = sorted(
        eligible,
        key=lambda r: (r["nominal_0p1m_M1_delta"], -min(r[f"{t}_log_odds"] for t in TEMPLATES)),
    )
    short = []
    for hit in rank:
        if not any(h["position"] == hit["position"] for h in short):
            short.append(hit)
        if len(short) == 5:
            break
    bio_layer = [z for z in historical if z["endpoint"] == "bli_binding_response"]
    if len(bio_layer) != 16 or not isclose(
        median(z["reported_retention_pct"] for z in bio_layer), 60
    ):
        raise ValueError("Unexpected historical panel")
    with (WORK / "synthetic_tpr_single_substitutions.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=variants[0].keys())
        writer.writeheader()
        writer.writerows(variants)
    data = {
        "public_parent_id": "US20250059258A1:SEQID181",
        "length": len(parent),
        "count": len(variants),
        "input_scores_sha256": hashes,
        "scenarios": SCENARIOS,
        "base": base,
        "chemistry_pass": sum(x["chemistry_pass"] for x in variants),
        "mpnn_pass": sum(x["positive_on_both_backbones"] for x in variants),
        "both_main": sum(v["chemistry_pass"] and v["positive_on_both_backbones"] for v in variants),
        "both": len(rank),
        "shortlist": short,
        "historical": historical,
        "folding_ddg": None,
        "binding_ddg": None,
        "maskrgnn": None,
    }
    (WORK / "results.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    screen()
