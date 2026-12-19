"""Retrospective aggregate ranks from pinned, already transcribed Lu and Delmar site tables."""

import csv
import json
import math
from collections import defaultdict
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parents[2]
LU = "mechanism-site-audit/lu_ranked_sites.tsv"
DELMAR = "mechanism-library/extracted/delmar2019_data_s1.csv"
SUMMARY = "mechanism-site-audit/summary.json"
PINNED = {
    LU: "a9fde2c5ac50e148bce3e364ab36875dea0df158fd4a10c330e6b9231158b2f5",
    DELMAR: "75f7b7c8e7abc65f030eae08bee26b0ead541b5d2bed934a63be29a4234d1d16",
    SUMMARY: "16e9613480908b1f842d442095b253d821bf9b0c369b100a1a19a88661a75703",
}
METHODS = ("m1", "baseline")
METRICS = ("auroc", "average_precision")


def _metrics(scores, labels, weights):
    """Use one PR step per distinct threshold and half credit for ROC ties."""
    rows = list(zip(scores, labels, weights, strict=True))
    if any(
        not math.isfinite(x) or y not in (0, 1) or not math.isfinite(w) or w <= 0
        for x, y, w in rows
    ):
        raise ValueError("Invalid site score, label or weight")
    tp = fp = wins = area = 0.0
    for _, block in groupby(sorted(rows, reverse=True), key=lambda r: r[0]):
        tied = list(block)
        p = math.fsum(w for _, y, w in tied if y)
        n = math.fsum(w for _, y, w in tied if not y)
        wins += n * (tp + p / 2)
        tp += p
        fp += n
        area += p * tp / (tp + fp)
    return dict(
        auroc=wins / (tp * fp) if tp and fp else None,
        average_precision=area / tp if tp else None,
    )


def _pool(rows, sizes=None):
    if not rows:
        raise ValueError("Empty panel")
    labels = [r["positive"] for r in rows]
    weights = [1 / sizes[r["group"]] if sizes else 1 for r in rows]
    return dict(
        sites=len(rows),
        positives=sum(labels),
        prevalence=math.fsum(w for w, y in zip(weights, labels, strict=True) if y)
        / math.fsum(weights),
        **{k: _metrics([r[k] for r in rows], labels, weights) for k in METHODS},
    )


def _group_summary(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[r["group"]].append(r)
    positive_groups = [g for g in groups.values() if any(r["positive"] for r in g)]
    mixed = [_pool(g) for g in positive_groups if not all(r["positive"] for r in g)]
    if not mixed:
        raise ValueError("No antibody with both classes")
    pairs = [g["positives"] * (g["sites"] - g["positives"]) for g in mixed]
    macro = {k: {metric: fmean(g[k][metric] for g in mixed) for metric in METRICS} for k in METHODS}
    return dict(
        all=_pool(rows),
        antibodies_represented=len(groups),
        antibodies_with_reports=len(positive_groups),
        antibodies_without_reports=len(groups) - len(positive_groups),
        reported_subset=_pool([r for g in positive_groups for r in g]),
        antibody_balanced_pool=_pool(rows, {k: len(v) for k, v in groups.items()}),
        antibody_macro=dict(
            antibodies=len(mixed),
            sites=sum(g["sites"] for g in mixed),
            positives=sum(g["positives"] for g in mixed),
            prevalence=fmean(g["prevalence"] for g in mixed),
            **macro,
        ),
        within_antibody_pair_weighted=dict(
            pairs=sum(pairs),
            **{
                k: math.fsum(n * g[k]["auroc"] for n, g in zip(pairs, mixed, strict=True))
                / sum(pairs)
                for k in METHODS
            },
        ),
    )


def _check(panel, key, archived, field):
    if (
        panel["sites"] != archived["sites"]
        or panel["positives"] != archived["positives"]
        or round(panel[key]["auroc"], 4) != archived[field]
    ):
        raise ValueError("Historical site counts or AUROC disagree")


def _lu(path, previous):
    controls = {"deamidation": {"NG", "NS"}, "isomerization": {"DG", "DS"}}
    rows = defaultdict(list)
    seen = set()
    with path.open(newline="", encoding="utf-8") as stream:
        for record in csv.DictReader(stream, delimiter="\t"):
            endpoint = record["endpoint"]
            key = endpoint, record["site"]
            if not record["mab"] or not record["site"] or key in seen or endpoint not in controls:
                raise ValueError("Invalid Lu record")
            seen.add(key)
            rows[endpoint].append(
                dict(
                    group=record["mab"],
                    positive=bool(record["reported_pp"]),
                    m1=float(record["m1_score"]),
                    baseline=int(record["motif"] in controls[endpoint]),
                )
            )
    result = {}
    for endpoint in controls:
        archived = previous[endpoint]["lu2019_131_mabs_pH8.5_40C_1wk"]
        report = _group_summary(rows[endpoint])
        within = report["within_antibody_pair_weighted"]
        for method, prefix in (("m1", ""), ("baseline", "motif_baseline_")):
            all_key = "all_131_mabs" if method == "m1" else "motif_baseline_all_mabs"
            part = archived[prefix + "mabs_with_a_reported_site"]
            _check(report["all"], method, archived[all_key], "pooled_auc")
            _check(report["reported_subset"], method, part, "pooled_auc")
            if (
                within["pairs"] != part["within_protein_pairs"]
                or report["antibody_macro"]["antibodies"] != part["proteins"]
                or round(within[method], 4) != part["within_protein_auc"]
            ):
                raise ValueError("Historical within-antibody AUROC disagrees")
        result[endpoint] = report | {"contrast": "reported_vs_unlabelled", "source_antibodies": 131}
    return result


def _delmar(path, previous):
    rows, seen = [], set()
    with path.open(newline="", encoding="utf-8") as stream:
        for record in csv.DictReader(stream):
            days = float(record["robinson_pentapeptide_half_life_days"])
            if (
                not record["ID"]
                or record["ID"] in seen
                or record["published_split"] not in {"training", "validation"}
                or record["is_deam"] not in {"0", "1"}
                or not math.isfinite(days)
                or days <= 0
            ):
                raise ValueError("Invalid Delmar record")
            seen.add(record["ID"])
            # The archived M1 transform is strictly decreasing in this reference column.
            # Do not use the outcome-derived half_life_weeks or label_type as features.
            rows.append(
                dict(
                    validation=record["published_split"] == "validation",
                    positive=record["is_deam"] == "1",
                    m1=-days,
                    baseline=int(record["N+1"] == "G"),
                )
            )
    result = dict(
        all=_pool(rows),
        validation_subset=_pool([r for r in rows if r["validation"]]),
        contrast="published_binary_labels",
        antibody_macro=None,
        grouping_status="no_antibody_identifier",
    )
    old = previous["deamidation"]["delmar2019_971_asn_pH8_40C"]
    for panel, split in (("all", "all"), ("validation_subset", "validation")):
        _check(result[panel], "m1", old[split], "m1_sequence_score")
        _check(result[panel], "baseline", old[split], "reference_NG_only")
    return result


def run_audit(outputs: Path) -> dict:
    root = outputs / "alkaliprotein"
    if any(sha256((root / name).read_bytes()).hexdigest() != h for name, h in PINNED.items()):
        raise ValueError("Changed historical site archive")
    archived = json.loads((root / SUMMARY).read_text(encoding="utf-8"))
    return dict(
        status="retrospective_site_ranking_only",
        sha256=PINNED.copy(),
        lu=_lu(root / LU, archived),
        delmar=_delmar(root / DELMAR, archived),
        scope=(
            "AUPRC uses non-interpolated average precision with block ties. Prevalence is "
            "constant-score AP. Controls follow the archived motif baselines. Lu uses archived "
            "three-decimal scores. Missing reports are unlabelled, not measured negatives. "
            "The reported subset is selected by outcome. Antibody macro averages within "
            "antibodies with both classes. Balanced pooling gives equal total mass to each "
            "represented antibody, including those without reports, and compares across "
            "antibodies. Pair weighting pools only within-antibody contrasts. Delmar validation "
            "is included in all rows. No independent external performance is inferred."
        ),
    )


if __name__ == "__main__":
    print(json.dumps(run_audit(ROOT / "outputs"), allow_nan=False, indent=2))
