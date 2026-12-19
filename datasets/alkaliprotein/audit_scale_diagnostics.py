#!/usr/bin/env python3
"""Diagnostics the alkali-lability method owes its own claims.

Six questions, none of which changes a rule or a coefficient:

A  Aggregation. The protein score averages a bounded function of log half-life.
   Parallel first-order chemistry adds rates. This block reports both and says
   where they disagree, and how much of each one is chain length.
B  Composition. If an ordinal module gives one band to a whole residue class,
   its protein score is an affine function of composition. This block fits that
   and reports the residual.
C  pH. M1 keeps pH 7.4 half-lives up to pH 13.7 and calls it an extrapolation.
   This block applies a first-order hydroxide rescaling to the same half-lives
   and reports what survives: the site order, or the numbers.
D  Statistics. Every published ranking number here gets a bootstrap interval
   and a permutation p. Clustered panels are resampled by cluster.
E  Baselines. An NG/NS motif count is the thing to beat. This block runs it on
   the same rows as the score.
F  Resolution. The (10 - floor) / length ceiling is applied to every comparison
   the methods note makes, not only to the ones that fail it.

Run: python audit_scale_diagnostics.py --output <dir>
"""

import argparse
import csv
import json
import math
import random
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import audit_mechanism_sites as sites_audit  # noqa: E402
from alkali_lability_score import (  # noqa: E402
    UNSPECIFIED_DAYS,
    UNSTABLE_END,
    lability_score,
    score_chain,
)
from audit_affinity_ligands import (  # noqa: E402
    PARENTS,
    PROTEIN_L,
    carried_geometry,
    database_panels,
    naoh_ph,
    parent_context,
    protein_g_variants,
    protein_l_variants,
)
from mechanisms import MODULES, score_construct  # noqa: E402
from mechanisms.common import BASELINE_SCORE  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
OUTPUT = REPO / "outputs/alkaliprotein/scale-diagnostics"
CIP_TEMPERATURE_C = 25.0
PANEL_MOLAR = 0.1
BOOTSTRAP = 4000
PERMUTATIONS = 4000
SEED = 20261211

# Patel and Borchardt 1990 (Pharm Res 7:703) read the succinimide route as specific
# base catalysis above about pH 6: one log of rate per pH unit. The rescaling below
# is that slope applied to the pentapeptide table, nothing more.
OH_DECADES_PER_PH = 1.0
TABLE_PH = 7.4


# ---------------------------------------------------------------- small statistics


def _ranks(values):
    order = np.argsort(values, kind="mergesort")
    ranked = np.empty(len(values), dtype=float)
    sorted_values = np.asarray(values, dtype=float)[order]
    index = 0
    while index < len(order):
        stop = index
        while stop + 1 < len(order) and sorted_values[stop + 1] == sorted_values[index]:
            stop += 1
        ranked[order[index : stop + 1]] = (index + stop) / 2 + 1
        index = stop + 1
    return ranked


def auc(scores, labels):
    """Mann-Whitney AUC with ties at one half."""
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=bool)
    positives = int(labels.sum())
    negatives = len(labels) - positives
    if not positives or not negatives:
        return None
    ranked = _ranks(scores)
    return (ranked[labels].sum() - positives * (positives + 1) / 2) / (positives * negatives)


def spearman(xs, ys):
    if len(xs) < 3:
        return None
    rx, ry = _ranks(xs), _ranks(ys)
    rx = rx - rx.mean()
    ry = ry - ry.mean()
    denominator = math.sqrt(float((rx**2).sum() * (ry**2).sum()))
    return float((rx * ry).sum() / denominator) if denominator else None


def _percentile_interval(samples, level=0.95):
    usable = [value for value in samples if value is not None and math.isfinite(value)]
    if len(usable) < 20:
        return None
    low = (1 - level) / 2 * 100
    return [
        round(float(np.percentile(usable, low)), 4),
        round(float(np.percentile(usable, 100 - low)), 4),
    ]


def auc_with_interval(scores, labels, *, groups=None, rng=None):
    """AUC, a bootstrap interval and a label-permutation p value.

    `groups` resamples and permutes inside clusters, so repeated sites of one
    antibody do not count as independent evidence.
    """
    rng = rng or random.Random(SEED)
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels, dtype=bool)
    observed = auc(scores, labels)
    if observed is None:
        return None
    numpy_rng = np.random.default_rng(rng.randrange(1 << 32))
    if groups is None:
        draws = [
            auc(scores[pick], labels[pick])
            for pick in numpy_rng.integers(0, len(scores), size=(BOOTSTRAP, len(scores)))
        ]
        null = [
            auc(scores, labels[numpy_rng.permutation(len(labels))]) for _ in range(PERMUTATIONS)
        ]
    else:
        buckets = defaultdict(list)
        for index, group in enumerate(groups):
            buckets[group].append(index)
        keys = list(buckets)
        draws = []
        for _ in range(BOOTSTRAP):
            pick = np.concatenate(
                [buckets[keys[k]] for k in numpy_rng.integers(0, len(keys), size=len(keys))]
            )
            draws.append(auc(scores[pick], labels[pick]))
        null = []
        for _ in range(PERMUTATIONS):
            shuffled = labels.copy()
            for members in buckets.values():
                members = np.asarray(members)
                shuffled[members] = labels[numpy_rng.permutation(members)]
            null.append(auc(scores, shuffled))
    null = [value for value in null if value is not None]
    extreme = sum(value >= observed for value in null)
    return {
        "auc": round(float(observed), 4),
        "ci95": _percentile_interval(draws),
        "permutation_p": round((extreme + 1) / (len(null) + 1), 4),
        "n": int(len(scores)),
        "positives": int(labels.sum()),
        "clustered": groups is not None,
    }


def paired_auc_gap(scores_a, scores_b, labels, *, groups=None, rng=None):
    """Bootstrap interval for AUC(a) - AUC(b) on the same rows."""
    rng = rng or random.Random(SEED + 1)
    a = np.asarray(scores_a, dtype=float)
    b = np.asarray(scores_b, dtype=float)
    labels = np.asarray(labels, dtype=bool)
    first, second = auc(a, labels), auc(b, labels)
    if first is None or second is None:
        return None
    observed = first - second
    numpy_rng = np.random.default_rng(rng.randrange(1 << 32))
    if groups is None:
        draws = []
        for pick in numpy_rng.integers(0, len(a), size=(BOOTSTRAP, len(a))):
            left, right = auc(a[pick], labels[pick]), auc(b[pick], labels[pick])
            draws.append(None if left is None or right is None else left - right)
    else:
        buckets = defaultdict(list)
        for index, group in enumerate(groups):
            buckets[group].append(index)
        keys = list(buckets)
        draws = []
        for _ in range(BOOTSTRAP):
            pick = np.concatenate(
                [buckets[keys[k]] for k in numpy_rng.integers(0, len(keys), size=len(keys))]
            )
            left, right = auc(a[pick], labels[pick]), auc(b[pick], labels[pick])
            draws.append(None if left is None or right is None else left - right)
    interval = _percentile_interval(draws)
    return {
        "delta_auc": round(float(observed), 4),
        "ci95": interval,
        "excludes_zero": bool(interval and (interval[0] > 0 or interval[1] < 0)),
    }


def spearman_with_interval(xs, ys, *, rng=None):
    rng = rng or random.Random(SEED + 2)
    xs = np.asarray(xs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    observed = spearman(xs, ys)
    if observed is None:
        return None
    numpy_rng = np.random.default_rng(rng.randrange(1 << 32))
    draws = []
    for pick in numpy_rng.integers(0, len(xs), size=(BOOTSTRAP, len(xs))):
        if len(set(xs[pick])) < 2 or len(set(ys[pick])) < 2:
            continue
        draws.append(spearman(xs[pick], ys[pick]))
    null = [spearman(xs, ys[numpy_rng.permutation(len(ys))]) for _ in range(PERMUTATIONS)]
    null = [value for value in null if value is not None]
    extreme = sum(abs(value) >= abs(observed) for value in null)
    return {
        "spearman": round(float(observed), 4),
        "ci95": _percentile_interval(draws),
        "permutation_p_two_sided": round((extreme + 1) / (len(null) + 1), 4),
        "n": int(len(xs)),
    }


def sign_test(successes, trials):
    """Exact one-sided binomial p against a coin flip."""
    tail = sum(math.comb(trials, k) for k in range(successes, trials + 1)) / 2**trials
    return {"successes": successes, "trials": trials, "one_sided_p": round(tail, 4)}


# ------------------------------------------------------------------ A aggregation


def effective_half_lives(sequence, geometry=None):
    """Per-residue effective half-life in days, with the placeholder marked."""
    rows = []
    for row in score_chain(sequence, geometry)["residues"]:
        days = row["half_life_days"] * row["structure_factor"] * row["retardation_factor"]
        rows.append(
            {
                "position": row["position"],
                "residue": row["residue"],
                "days": days,
                "covered": row["half_life_days"] != UNSPECIFIED_DAYS,
                "score": row["structure_score"],
            }
        )
    return rows


def aggregate(sequence, geometry=None, *, contact_days=1.0):
    """Mean score, rate sum and expected events for one chain.

    The rate sum counts only residues a published rule reaches. The mean counts
    every residue, which is what dilutes it. Expected events is the quantity the
    rate sum stands for: how many of these residues have reacted after a contact
    time, if the reactions are independent and first order.
    """
    rows = effective_half_lives(sequence, geometry)
    covered = [row for row in rows if row["covered"]]
    rate_sum = math.fsum(math.log(2) / row["days"] for row in covered)
    events = math.fsum(1 - 0.5 ** (contact_days / row["days"]) for row in covered)
    return {
        "length": len(rows),
        "covered_units": len(covered),
        "coverage": len(covered) / len(rows),
        "mean_score": math.fsum(row["score"] for row in rows) / len(rows),
        "covered_mean_score": (
            math.fsum(row["score"] for row in covered) / len(covered) if covered else None
        ),
        "rate_sum_per_day": rate_sum,
        "expected_events_1d": events,
        "max_site_score": max(row["score"] for row in rows),
    }


def aggregation_block(exposure):
    """Compare the two aggregations on the ligand panel and on a padding test."""
    ligands = []
    for name, (_, label, entry, chain_id, _) in PARENTS.items():
        context = parent_context(entry, chain_id)
        sequence = context["sequence"]
        geometry = carried_geometry(sequence, context)
        summary = aggregate(sequence, geometry)
        ligands.append({"ligand": name, "label": label, "pdb": f"{entry}:{chain_id}", **summary})
    means = [row["mean_score"] for row in ligands]
    rates = [row["rate_sum_per_day"] for row in ligands]
    lengths = [float(row["length"]) for row in ligands]
    discordant = [
        {
            "pair": [ligands[i]["ligand"], ligands[j]["ligand"]],
            "mean": [round(means[i], 4), round(means[j], 4)],
            "rate_sum_per_day": [round(rates[i], 5), round(rates[j], 5)],
        }
        for i in range(len(ligands))
        for j in range(i + 1, len(ligands))
        if (means[i] - means[j]) * (rates[i] - rates[j]) < 0
    ]
    # Padding test: the same chemistry with inert residues appended. Alanine has no
    # M1 rule, so every added residue sits on the placeholder.
    probe = "GSNGASGI"
    padded = {pad: aggregate(probe + "A" * pad) for pad in (0, 8, 24, 56, 120)}
    return {
        "question": "蛋白分是对有界函数取平均，并行一级反应应当相加速率",
        "contact_days_for_expected_events": 1.0,
        "ligands": [
            {
                key: (round(value, 5) if isinstance(value, float) else value)
                for key, value in row.items()
            }
            for row in ligands
        ],
        "mean_vs_rate_sum_spearman": round(spearman(means, rates), 4),
        "discordant_pairs": len(discordant),
        "discordant_examples": discordant[:6],
        "length_dependence": {
            "mean_score_vs_length_spearman": round(spearman(means, lengths), 4),
            "rate_sum_vs_length_spearman": round(spearman(rates, lengths), 4),
            "covered_mean_vs_length_spearman": round(
                spearman([row["covered_mean_score"] for row in ligands], lengths), 4
            ),
        },
        "padding_test": {
            "sequence": probe + " + n x Ala",
            "note": "追加的丙氨酸没有 M1 规则，化学没有变化",
            "rows": [
                {
                    "added_alanine": pad,
                    "length": row["length"],
                    "mean_score": round(row["mean_score"], 4),
                    "covered_mean_score": round(row["covered_mean_score"], 4),
                    "rate_sum_per_day": round(row["rate_sum_per_day"], 5),
                    "expected_events_1d": round(row["expected_events_1d"], 5),
                }
                for pad, row in padded.items()
            ],
            "mean_score_ratio_0_to_120": round(
                padded[0]["mean_score"] / padded[120]["mean_score"], 3
            ),
            "rate_sum_ratio_0_to_120": round(
                padded[0]["rate_sum_per_day"] / padded[120]["rate_sum_per_day"], 3
            ),
        },
    }


# ------------------------------------------------------------------ B composition


def _ols_r2(design, target):
    design = np.asarray(design, dtype=float)
    target = np.asarray(target, dtype=float)
    design = np.column_stack([np.ones(len(design)), design])
    coefficients, *_ = np.linalg.lstsq(design, target, rcond=None)
    residual = target - design @ coefficients
    total = ((target - target.mean()) ** 2).sum()
    return {
        "r2": round(float(1 - (residual**2).sum() / total), 4) if total > 0 else None,
        "coefficients": [round(float(value), 4) for value in coefficients],
        "max_abs_residual": round(float(np.abs(residual).max()), 5),
    }


COMPOSITION_FEATURES = {
    "M1": ("N", "D", "Q"),
    "M2": ("S", "T", "G", "D", "N"),
    "M3": ("S", "T", "C"),
    "M4": ("K", "C", "H", "R", "M", "Y", "W", "F"),
}


def composition_block(exposure):
    """Ask how much of each module's protein score is amino-acid composition."""
    chains = []
    for name, (_, _, entry, chain_id, _) in PARENTS.items():
        sequence = parent_context(entry, chain_id)["sequence"]
        report = score_construct(sequence, exposure=exposure)
        chains.append(
            {
                "ligand": name,
                "sequence": sequence,
                "length": len(sequence),
                "modules": {code: report["modules"][code]["protein_score"] for code in MODULES},
                "prior_module": report["chemical_prior"]["module"],
                "attribution": report["chemical_prior"]["attribution"],
                "prior_score": report["chemical_prior"]["score"],
            }
        )
    fits = {}
    for code, residues in COMPOSITION_FEATURES.items():
        usable = [row for row in chains if row["modules"][code] is not None]
        if len(usable) <= len(residues) + 1:
            continue
        design = [
            [row["sequence"].count(residue) / row["length"] for residue in residues]
            for row in usable
        ]
        fits[code] = {
            "residues": list(residues),
            "chains": len(usable),
            **_ols_r2(design, [row["modules"][code] for row in usable]),
        }
    by_module = defaultdict(list)
    for row in chains:
        by_module[row["prior_module"] or row["attribution"]].append(row["ligand"])
    return {
        "question": "序数档给整类残基同一个分，模块蛋白分还剩多少不是组成",
        "composition_fit": fits,
        "prior_module_counts": {code: sorted(names) for code, names in by_module.items()},
        "chains": [
            {
                "ligand": row["ligand"],
                "length": row["length"],
                "modules": {
                    code: (None if value is None else round(value, 4))
                    for code, value in row["modules"].items()
                },
                "prior_module": row["prior_module"],
                "attribution": row["attribution"],
                "prior_score": None if row["prior_score"] is None else round(row["prior_score"], 4),
            }
            for row in chains
        ],
    }


# ------------------------------------------------------------------ C pH rescaling


def ph_block(target_ph=None, *, naoh_molar=None):
    """Apply a first-order hydroxide rescaling and report what it costs."""
    if target_ph is None:
        naoh_molar = PANEL_MOLAR if naoh_molar is None else naoh_molar
        target_ph = naoh_ph(naoh_molar)
    elif naoh_molar is not None and not math.isclose(target_ph, naoh_ph(naoh_molar)):
        raise ValueError("Conflicting pH and concentration for sensitivity analysis")
    factor = 10 ** (-OH_DECADES_PER_PH * (target_ph - TABLE_PH))
    anchors = {
        "Ser-Asn-Gly": 0.96,
        "Gly-Asn-Ser": 11.8,
        "Gly-Asn-Thr": 39.8,
        "Pro-Asn-Ile": 455.0,
        "placeholder": UNSPECIFIED_DAYS,
    }
    rescaled = {
        name: {
            "table_days": days,
            "table_score": round(lability_score(days), 4),
            "rescaled_days": days * factor,
            "rescaled_hours": round(days * factor * 24, 4),
            "rescaled_score": round(lability_score(days * factor), 4),
        }
        for name, days in anchors.items()
    }
    spread_table = rescaled["Ser-Asn-Gly"]["table_score"] - rescaled["Pro-Asn-Ile"]["table_score"]
    spread_rescaled = (
        rescaled["Ser-Asn-Gly"]["rescaled_score"] - rescaled["Pro-Asn-Ile"]["rescaled_score"]
    )
    chains = []
    for name, (_, _, entry, chain_id, _) in PARENTS.items():
        sequence = parent_context(entry, chain_id)["sequence"]
        rows = effective_half_lives(sequence)
        covered = [row for row in rows if row["covered"]]
        if not covered:
            continue
        saturated = sum(lability_score(row["days"] * factor) > 9.99 for row in covered)
        chains.append(
            {
                "ligand": name,
                "covered_units": len(covered),
                "sites_above_9_99": saturated,
                "saturated_share": round(saturated / len(covered), 3),
                "m1_mean_table": round(
                    math.fsum(lability_score(row["days"]) for row in rows) / len(rows), 4
                ),
                "m1_mean_rescaled": round(
                    math.fsum(
                        lability_score(row["days"] * factor if row["covered"] else row["days"])
                        for row in rows
                    )
                    / len(rows),
                    4,
                ),
            }
        )
    return {
        "question": f"pH {target_ph:.3f} 下的假设性统一缩放，仅用于灵敏度诊断",
        "target_ph": round(target_ph, 3),
        "naoh_molar": naoh_molar,
        "slope_decades_per_ph_unit": OH_DECADES_PER_PH,
        "rate_factor": factor,
        "anchors": rescaled,
        "score_spread_fast_minus_slow": {
            "at_table_ph": round(spread_table, 4),
            "after_rescaling": round(spread_rescaled, 4),
            "retained_share": round(spread_rescaled / spread_table, 4),
        },
        "site_rank_preserved": True,
        "site_rank_note": "统一乘一个常数是半衰期上的单调变换，位点次序不变，模块之间的比较会变",
        "chains": chains,
        "contact_time_note": {
            "typical_cip_contact_min": 10,
            "fastest_rescaled_half_life_min": round(
                rescaled["Ser-Asn-Gly"]["rescaled_days"] * 24 * 60, 4
            ),
        },
    }


# ------------------------------------------------------------------- D statistics


def _delmar_rows():
    rows = []
    for record in csv.DictReader(sites_audit.DELMAR.open()):
        if (
            record["is_deam"] not in ("0", "1")
            or not record["robinson_pentapeptide_half_life_days"]
        ):
            continue
        days = float(record["robinson_pentapeptide_half_life_days"])
        rows.append(
            {
                "label": record["is_deam"] == "1",
                "split": record["published_split"],
                "score": lability_score(days),
                "ng": float(record["N+1"] == "G"),
                "sasa": float(record["SASA"]),
                "group": record.get("pdb") or record.get("protein") or "all",
            }
        )
    return rows


def statistics_block():
    """Intervals and permutation tests for every ranking number the note reports."""
    rng = random.Random(SEED)
    out = {}

    lu = sites_audit.lu_panel()
    for endpoint, motif in (("deamidation", ("NG", "NS")), ("isomerization", ("DG", "DS"))):
        rows = lu[endpoint]["_rows"]
        assayed_mabs = {row["group"] for row in rows if row["label"]}
        subset = [row for row in rows if row["group"] in assayed_mabs]
        scores = [row["score"] for row in subset]
        labels = [row["label"] for row in subset]
        groups = [row["group"] for row in subset]
        motif_scores = [float(row["motif"] in motif) for row in subset]
        out[f"lu2019_{endpoint}"] = {
            "panel": f"Lu 2019，131 株中有该类报告的 {len(assayed_mabs)} 株",
            "labels": "reported_vs_unlabelled",
            "full_panel": lu[endpoint]["all_131_mabs"],
            "score": auc_with_interval(scores, labels, groups=groups, rng=rng),
            "motif_baseline": auc_with_interval(motif_scores, labels, groups=groups, rng=rng),
            "gap_vs_motif": paired_auc_gap(scores, motif_scores, labels, groups=groups, rng=rng),
        }

    delmar = _delmar_rows()
    for split in ("all", "validation"):
        subset = delmar if split == "all" else [r for r in delmar if r["split"] == "validation"]
        scores = [row["score"] for row in subset]
        labels = [row["label"] for row in subset]
        motif_scores = [row["ng"] for row in subset]
        out[f"delmar2019_{split}"] = {
            "panel": "Delmar 2019 Data S1，pH 8、40 °C",
            "score": auc_with_interval(scores, labels, rng=rng),
            "motif_baseline": auc_with_interval(motif_scores, labels, rng=rng),
            "gap_vs_motif": paired_auc_gap(scores, motif_scores, labels, rng=rng),
        }

    _, ngome_rows = sites_audit.ngome_panel()
    scores = [row["score"] for row in ngome_rows]
    labels = [row["label"] for row in ngome_rows]
    groups = [row["group"] for row in ngome_rows]
    motif_scores = [row["motif_hit"] for row in ngome_rows]
    out["ngome2015"] = {
        "panel": "NGOME 2015 文献汇编位点",
        "score": auc_with_interval(scores, labels, groups=groups, rng=rng),
        "motif_baseline": auc_with_interval(motif_scores, labels, groups=groups, rng=rng),
        "gap_vs_motif": paired_auc_gap(scores, motif_scores, labels, groups=groups, rng=rng),
    }

    for residue in "ND":
        pairs = []
        for record in csv.DictReader(sites_audit.SYDOW.open()):
            motif = record["motif"]
            if record["residue"] != residue or len(motif) != 2 or not record["modified_percent"]:
                continue
            delta = float(record["modified_percent"]) - float(
                record["modified_percent_unstressed"] or 0
            )
            scores = sites_audit.m1_site_scores("G" + motif + "G", residue)
            if 2 in scores:
                pairs.append((scores[2], delta))
        out[f"sydow2014_{residue}"] = {
            "panel": "Sydow 2014，pH 6.0、40 °C、14 天，只取已经发生修饰的位点",
            "note": "全部位点都是阳性，这里比较的是修饰幅度，不是能否分出热点",
            **spearman_with_interval([p[0] for p in pairs], [p[1] for p in pairs], rng=rng),
        }
    return out


def ligand_statistics_block(exposure):
    """The affinity-capacity comparisons, with clusters and ties made explicit."""
    rng = random.Random(SEED + 7)
    protein_l = protein_l_variants(exposure)
    rows = protein_l["rows"]
    out = {}

    b3 = [row for row in rows if row["domain"] == "B3"]
    out["protein_l_B3"] = {
        "note": "同一结构域 27 个替换体，容量来自 US 2024/0391984 A1 表 6",
        **(spearman_with_interval([r["asn"] for r in b3], [r["capacity"] for r in b3], rng=rng)),
        "distinct_asn_values": len({round(r["asn"], 6) for r in b3}),
    }

    for variant in ("YHY", "QAQ", "NNN"):
        across = [row for row in rows if row["variant"] == variant]
        if len(across) < 3:
            continue
        out[f"protein_l_across_domains_{variant}"] = {
            "note": f"同一套替换 {variant} 放在九个结构域上，骨架不同，容量差需要折叠",
            **(
                spearman_with_interval(
                    [r["asn"] for r in across], [r["capacity"] for r in across], rng=rng
                )
            ),
            "distinct_asn_values": len({round(r["asn"], 6) for r in across}),
        }

    # Within-domain pair counting, resampled by domain rather than by pair.
    domains = sorted({row["domain"] for row in rows})
    by_domain = {domain: [row for row in rows if row["domain"] == domain] for domain in domains}

    def concordance(selection):
        correct = tied = total = 0
        for domain in selection:
            members = by_domain[domain]
            for left in members:
                for right in members:
                    if left["capacity"] <= right["capacity"]:
                        continue
                    total += 1
                    if math.isclose(left["asn"], right["asn"]):
                        tied += 1
                    elif left["asn"] < right["asn"]:
                        correct += 1
        return correct, tied, total

    correct, tied, total = concordance(domains)
    numpy_rng = np.random.default_rng(SEED + 11)
    draws = []
    for _ in range(BOOTSTRAP):
        pick = [domains[k] for k in numpy_rng.integers(0, len(domains), size=len(domains))]
        c, t, n = concordance(pick)
        if n - t:
            draws.append(c / (n - t))
    out["protein_l_within_domain_pairs"] = {
        "note": "成对计数不独立，按结构域做聚类自助",
        "correct": correct,
        "tied": tied,
        "total": total,
        "accuracy_excluding_ties": round(correct / (total - tied), 4) if total > tied else None,
        "coverage": round((total - tied) / total, 4) if total else None,
        "concordance_half_ties": round((correct + tied / 2) / total, 4) if total else None,
        "ci95_cluster_bootstrap": _percentile_interval(draws),
        "clusters": len(domains),
    }

    protein_g = protein_g_variants(exposure)
    out["protein_g_pairs"] = {
        "note": "Gülich 等图 3 的四对先后关系",
        **sign_test(protein_g["correct"], protein_g["total"]),
        "margins": [round(pair["margin"], 4) for pair in protein_g["pairs"]],
    }

    panels = database_panels(include_rows=True)
    for family, panel in panels.items():
        for condition, verdict in panel["by_condition"].items():
            if verdict.get("status") != "compared":
                continue
            group = [
                row
                for row in panel["rows"]
                if f"{row['naoh_molar'] or '?'}M_{row['duration_h'] or '?'}h" == condition
            ]
            if len(group) < 3:
                continue
            out[f"{family}_{condition}"] = {
                "note": panel["label"],
                **spearman_with_interval(
                    [row["asn"] for row in group],
                    [row["retention_percent"] for row in group],
                    rng=rng,
                ),
            }
    return out


# -------------------------------------------------------------------- E baselines


def baseline_block(exposure):
    """Naive counts on the same rows as the protein-level comparisons."""
    protein_l = protein_l_variants(exposure)
    rows = protein_l["rows"]

    def counts(row):
        sequence_ng = len(row["ng_motifs"])
        return {
            "asn_component": row["asn"],
            "ng_per_residue": sequence_ng,
            "asn_count": row["asn_count"],
        }

    out = {}
    for label, subset in (
        ("protein_l_B3", [r for r in rows if r["domain"] == "B3"]),
        ("protein_l_across_domains", [r for r in rows if r["variant"] in ("YHY", "QAQ", "NNN")]),
        ("protein_l_all_rows", rows),
    ):
        capacities = [row["capacity"] for row in subset]
        out[label] = {"n": len(subset)} | {
            name: round(spearman([counts(row)[name] for row in subset], capacities), 4)
            for name in ("asn_component", "ng_per_residue", "asn_count")
        }

    panels = database_panels(include_rows=True)
    for family, panel in panels.items():
        for condition, verdict in panel["by_condition"].items():
            if verdict.get("status") != "compared":
                continue
            group = [
                row
                for row in panel["rows"]
                if f"{row['naoh_molar'] or '?'}M_{row['duration_h'] or '?'}h" == condition
            ]
            if len(group) < 3:
                continue
            retention = [row["retention_percent"] for row in group]
            out[f"{family}_{condition}"] = {
                "n": len(group),
                "asn_component": round(spearman([row["asn"] for row in group], retention), 4),
                "asn_count": verdict["comparisons"]["asn_count"]["spearman"],
            }
    return out


# ------------------------------------------------------------------- F resolution


def resolution_block(exposure):
    """Apply the one-residue ceiling to every comparison, not only the failing ones."""
    entries = []
    pairwise = []
    protein_l = protein_l_variants(exposure)
    rows = protein_l["rows"]
    for domain in sorted({row["domain"] for row in rows}):
        members = [row for row in rows if row["domain"] == domain]
        chain_length = len(PROTEIN_L[domain])
        ceiling = (UNSTABLE_END - BASELINE_SCORE) / chain_length
        spans = [row["sequence_score"] for row in members]
        entries.append(
            {
                "comparison": f"蛋白 L {domain} 结构域内",
                "variants": len(members),
                "score_span": round(max(spans) - min(spans), 4),
                "one_residue_ceiling": round(ceiling, 4),
                "chain_length": chain_length,
            }
        )
        by_name = {row["variant"]: row for row in members}
        if "YHY" in by_name and "QAQ" in by_name:
            gap = abs(by_name["YHY"]["sequence_score"] - by_name["QAQ"]["sequence_score"])
            pairwise.append(
                {
                    "comparison": f"蛋白 L {domain} YHY 对 QAQ",
                    "score_gap": round(gap, 4),
                    "capacity_gap_points": by_name["YHY"]["capacity"] - by_name["QAQ"]["capacity"],
                    "one_residue_ceiling": round(ceiling, 4),
                    "above_ceiling": bool(gap >= ceiling),
                }
            )
    protein_g = protein_g_variants(exposure)
    margins = [pair["margin"] for pair in protein_g["pairs"]]
    g_ceiling = (UNSTABLE_END - BASELINE_SCORE) / 56
    entries.append(
        {
            "comparison": "蛋白 G C2 四对",
            "variants": len(protein_g["variants"]),
            "score_span": round(max(margins) - min(margins), 4),
            "largest_margin": round(max(margins), 4),
            "one_residue_ceiling": round(g_ceiling, 4),
            "chain_length": 56,
        }
    )
    for pair in protein_g["pairs"]:
        pairwise.append(
            {
                "comparison": f"蛋白 G {pair['more_durable']} 对 {pair['less_durable']}",
                "score_gap": round(pair["margin"], 4),
                "one_residue_ceiling": round(g_ceiling, 4),
                "above_ceiling": bool(pair["margin"] >= g_ceiling),
            }
        )
    for panel in database_panels().values():
        for condition, verdict in panel["by_condition"].items():
            entries.append(
                {
                    "comparison": f"{panel['label']} {condition}",
                    "variants": verdict["variants"],
                    "score_span": round(verdict["score_span"], 4),
                    "one_residue_ceiling": (
                        round(verdict["one_residue_ceiling"], 4)
                        if verdict["one_residue_ceiling"] is not None
                        else None
                    ),
                    "above_ceiling": (
                        not verdict["below_legacy_heuristic"]
                        if verdict["below_legacy_heuristic"] is not None
                        else None
                    ),
                    "status": verdict["status"],
                }
            )
    for entry in entries:
        if "above_ceiling" in entry:
            continue
        span = entry["score_span"]
        if "largest_margin" in entry:
            span = entry["largest_margin"]
        entry["above_ceiling"] = bool(span >= entry["one_residue_ceiling"])
    return {
        "question": "分辨率门槛对所有比较一视同仁地执行一次",
        "rule": "(10 - 0.372) / 链长",
        "entries": entries,
        "above": sum(entry["above_ceiling"] is True for entry in entries),
        "total": len(entries),
        "pairwise": pairwise,
        "pairwise_above": sum(entry["above_ceiling"] for entry in pairwise),
        "pairwise_total": len(pairwise),
    }


# -------------------------------------------------------------------------- main


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--naoh-molar", type=float, default=PANEL_MOLAR)
    parser.add_argument("--skip-statistics", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    exposure = {
        "ph": naoh_ph(args.naoh_molar),
        "temperature_c": CIP_TEMPERATURE_C,
        "alkali": "sodium_hydroxide",
    }
    summary = {
        "exposure": exposure | {"naoh_molar": args.naoh_molar},
        "bootstrap_draws": BOOTSTRAP,
        "permutations": PERMUTATIONS,
        "seed": SEED,
        "A_aggregation": aggregation_block(exposure),
        "B_composition": composition_block(exposure),
        "C_ph_rescaling": ph_block(exposure["ph"], naoh_molar=args.naoh_molar),
        "F_resolution": resolution_block(exposure),
        "E_baselines": baseline_block(exposure),
    }
    if not args.skip_statistics:
        summary["D_site_statistics"] = statistics_block()
        summary["D_ligand_statistics"] = ligand_statistics_block(exposure)
    (args.output / "diagnostics.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
