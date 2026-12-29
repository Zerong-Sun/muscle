"""Measured pH lookup and retrospective within-source diagnostics."""

import argparse
import csv
import json
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANEL = HERE.parents[1] / "ph_window/return.csv"
CASES = HERE.parents[3] / "prd/alkali/ph_window_tasks/inputs/G_checks.csv"
REVIEW = HERE.parent / "D/return_review.csv"
NUMERIC = {"exposure_ph", "hours", "post_delay_h", "return_ph"}
LIMITS = ("min_recovery_pct", "composition", "op", "composition_limit_pct")


def read(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def num(value):
    if value is None or str(value).strip() == "":
        return None
    d = Decimal(str(value))
    if not d.is_finite():
        raise ValueError("invalid number")
    return d


FIELDS = {
    "study",
    "material",
    *NUMERIC,
    "exposure_temp",
    "fraction",
    "reference_id",
    "arm",
    "stage",
    "recovery_method",
    "reference_kind",
    "pmcid",
    "formulation",
    "buffer",
    "temperature_c",
    "chain_headers",
    "batch",
    "denominator",
    "method",
    "source",
}


def stage(r):
    # Only the two published return-panel layouts have an implicit post-return stage.
    if "stage" not in r and (r.get("pmcid"), r.get("table_no")) in {
        ("PMC12407640", "3"),
        ("PMC12736099", "1"),
    }:
        return "post_return"
    return r.get("stage", "")


def matches(row, q):
    for k in FIELDS:
        if q.get(k) in (None, ""):
            continue
        v = stage(row) if k == "stage" else row.get(k)
        if k in NUMERIC:
            if num(v) != num(q[k]):
                return False
        elif v != q[k]:
            return False
    return True


def usable(row, k):
    return str(row.get(k + "_usable", "yes")).strip().lower() in (
        "true",
        "1",
        "yes",
        "ok",
        "usable",
        "y",
        "可用",
    )


def measured(data, q):
    if any(q.get(k) in ("", None) for k in ("study", "material", "exposure_ph")):
        raise ValueError("study, material and exposure_ph are required")
    result = {k: q.get(k, "") for k in ("case_id", "study", "material", "exposure_ph", *LIMITS)}
    result.update(
        status="unknown",
        failed="",
        missing="",
        source="",
        reference_id="",
        hours="",
        return_ph="",
        post_delay_h="",
        fraction="",
        measured_composition="",
        recovery_pct="",
        post_composition_pct="",
        flag="",
        stage=q.get("stage", "post_return"),
    )
    extra = set(q) - FIELDS - set(LIMITS) - {"case_id", "expected", "reason"}
    if extra:
        result["missing"] = "unsupported_filter:" + "|".join(sorted(extra))
        return result
    selected = [r for r in data if matches(r, q)]
    if len(selected) != 1:
        result["missing"] = "ambiguous_context" if selected else "not_observed"
        return result
    r = selected[0]
    for k in (
        "source",
        "reference_id",
        "hours",
        "return_ph",
        "post_delay_h",
        "fraction",
        "recovery_pct",
        "post_composition_pct",
        "flag",
    ):
        result[k] = r.get(k, "")
    result["stage"] = stage(r)
    result["measured_composition"] = r["composition"]
    if not result["stage"]:
        result["missing"] = "stage_unverified"
        return result
    if not all(q.get(k) not in ("", None) for k in LIMITS):
        result["missing"] = "rule_unconfigured"
        return result
    if q["op"] not in ("ge", "le") or q["composition"] not in (
        "SEC_monomer_pct",
        "SEC_aggregate_pct",
    ):
        raise ValueError("invalid comparison")
    if not all(r.get(k) for k in ("reference_id", "fraction", "recovery_method", "source")) or (
        r.get("flag") in {"conflict", "invalid_context"}
    ):
        result["missing"] = "unverified_context"
        return result
    fail = []
    unknown = []
    recovery = num(r["recovery_pct"])
    if recovery is None or not 0 <= recovery <= 100 or not usable(r, "recovery"):
        unknown.append("recovery_unverified")
    elif recovery < num(q["min_recovery_pct"]):
        fail.append("recovery")
    comp = num(r["post_composition_pct"])
    if r["composition"] != q["composition"]:
        unknown.append("different_composition")
    elif comp is None or not 0 <= comp <= 100 or not usable(r, "composition"):
        unknown.append("composition_missing_or_unverified")
    elif not (
        comp >= num(q["composition_limit_pct"])
        if q["op"] == "ge"
        else comp <= num(q["composition_limit_pct"])
    ):
        fail.append("composition")
    result.update(
        status="fail" if fail else "unknown" if unknown else "pass",
        failed="|".join(fail),
        missing="|".join(unknown),
    )
    return result


def valid(a):
    return num(a["recovery_pct"]) >= 90 and num(a["post_composition_pct"]) <= 5


def eligible(r):
    return (
        stage(r) == "post_return"
        and r.get("flag") not in {"conflict", "invalid_context"}
        and all(r.get(k) for k in ("reference_id", "fraction", "source", "recovery_method"))
        and all(usable(r, k) for k in ("composition", "recovery"))
        and all(
            num(r[k]) is not None and 0 <= num(r[k]) <= 100
            for k in ("recovery_pct", "post_composition_pct")
        )
    )


def diagnosis(data):
    groups = defaultdict(list)
    for r in data:
        if r["pmcid"] == "PMC12736099" and r["composition"] == "SEC_aggregate_pct":
            key = tuple(
                r.get(k, "")
                for k in (
                    "formulation",
                    "buffer",
                    "batch",
                    "reference_kind",
                    "denominator",
                    "method",
                    "study",
                    "material",
                    "hours",
                    "return_ph",
                    "post_delay_h",
                    "exposure_temp",
                    "fraction",
                    "reference_id",
                    "recovery_method",
                )
            )
            groups[key].append(r)
    preds = []
    for group in groups.values():
        by_x = {num(r["exposure_ph"]): r for r in group}
        if len(by_x) != len(group):
            raise ValueError("duplicate pH in a comparison group")
        for x in sorted(by_x)[1:-1]:
            truth = by_x[x]
            train = {p: r for p, r in by_x.items() if p != x and eligible(r)}
            if (
                not eligible(truth)
                or not any(p < x for p in train)
                or not any(p > x for p in train)
            ):
                continue
            lo = max(p for p in train if p < x)
            hi = min(p for p in train if p > x)
            near = min(train, key=lambda p: (abs(x - p), p))
            for method in ("nearest", "linear"):
                y = {}
                for k in ("recovery_pct", "post_composition_pct"):
                    if method == "nearest":
                        y[k] = num(train[near][k])
                    else:
                        y[k] = (num(train[lo][k]) * (hi - x) + num(train[hi][k]) * (x - lo)) / (
                            hi - lo
                        )
                preds.append(
                    dict(
                        study=truth["study"],
                        material=truth["material"],
                        test_id=truth["reference_id"] + "@" + str(x),
                        exposure_ph=x,
                        reference_id=truth["reference_id"],
                        method=method,
                        train_ids="|".join(
                            truth["reference_id"] + "@" + str(t) for t in sorted(train)
                        ),
                        used_ph=str(near) if method == "nearest" else f"{lo}|{hi}",
                        recovery_true=truth["recovery_pct"],
                        recovery_pred=y["recovery_pct"],
                        aggregate_true=truth["post_composition_pct"],
                        aggregate_pred=y["post_composition_pct"],
                        recovery_error_pp=abs(y["recovery_pct"] - num(truth["recovery_pct"])),
                        aggregate_error_pp=abs(
                            y["post_composition_pct"] - num(truth["post_composition_pct"])
                        ),
                        true_pass=int(valid(truth)),
                        pred_pass=int(valid(y)),
                    )
                )
    return preds


def summary(preds, data):
    results = []
    for material in ("DENO", "PEM", "pooled"):
        for method in ("nearest", "linear"):
            rows = [
                r
                for r in preds
                if (material == "pooled" or material == r["material"]) and r["method"] == method
            ]
            n = len(rows)
            targets = [
                r
                for r in data
                if r["pmcid"] == "PMC12736099"
                and (material == "pooled" or r["material"] == material)
                and num(r["exposure_ph"]) in {Decimal("3.2"), Decimal("3.3"), Decimal("3.4")}
            ]
            passed = sum(r["pred_pass"] for r in rows)
            wrong = sum(r["pred_pass"] and not r["true_pass"] for r in rows)
            entry = dict(
                study="Hong_2025",
                material=material,
                method=method,
                n=n,
                false_accept=wrong,
                accepted=passed,
                false_reject=sum(r["true_pass"] and not r["pred_pass"] for r in rows),
                risk=f"{wrong}/{passed}" if passed else "NA (0/0)",
                coverage=f"{n}/{len(targets)}",
                unknown_truth=sum(not eligible(r) for r in targets),
            )
            for k in ("recovery", "aggregate"):
                errs = [r[k + "_error_pp"] for r in rows]
                entry[k + "_mae_pp"] = round(sum(errs) / n, 4) if n else ""
                entry[k + "_min_pp"] = min(errs, default="")
                entry[k + "_max_pp"] = max(errs, default="")
            results.append(entry)
    return results


def batch(source, out, review=REVIEW):
    data = read(source)
    if review == REVIEW and Path(source).resolve() != PANEL.resolve():
        review = None
    out.mkdir(exist_ok=True, parents=True)
    checks = []
    for c in read(CASES):
        got = measured(data, c)
        got.update(expected=c["expected"], matched=int(c["expected"] == got["status"]))
        checks.append(got)
    write(out / "case_results.csv", checks)
    assert len(checks) == 15 and all(r["matched"] for r in checks)
    observed = []
    queries = []
    for r in data:
        q = {k: r[k] for k in ("study", "material", "exposure_ph")}
        if r["study"] == "Hong_2025":
            q.update(
                min_recovery_pct=90,
                composition="SEC_aggregate_pct",
                op="le",
                composition_limit_pct=5,
            )
        queries.append(q)
        observed.append(measured(data, q))
    assert len(observed) == 40
    write(out / "observed_windows.csv", observed)
    checked = read(review) if review and review.exists() else data
    if checked is not data:
        keys = ("study", "material", "reference_id", "exposure_ph", "hours", "fraction")
        for original, revised in zip(data, checked, strict=True):
            if any(original[k] != revised[k] for k in keys):
                raise ValueError("review and source panels differ")
    preds = diagnosis(checked)
    write(out / "predictions.csv", preds)
    write(out / "metrics.csv", summary(preds, checked))
    if review and review.exists():
        rev = read(review)
        diff = []
        for q in queries + read(CASES):
            a, b = measured(data, q), measured(rev, q)
            diff.append(
                dict(
                    case_id=a["case_id"],
                    study=a["study"],
                    material=a["material"],
                    exposure_ph=a["exposure_ph"],
                    before=a["status"],
                    after=b["status"],
                    changed=int(a["status"] != b["status"]),
                    qc=b["missing"],
                )
            )
        write(out / "review_replay.csv", diff)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", default=PANEL, type=Path)
    parser.add_argument("--out", default=HERE, type=Path)
    parser.add_argument("--query", type=json.loads, help="one JSON query, else run batch")
    parser.add_argument("--review", type=Path, default=REVIEW)
    args = parser.parse_args()
    if args.query is not None:
        print(json.dumps(measured(read(args.data), args.query), ensure_ascii=False))
    else:
        batch(args.data, args.out, args.review)
