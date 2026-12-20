"""Paired retrospective evaluation of complete numeric observations and predictions.
Python 3.10+. CSV and SQLite need only the standard library. DuckDB is optional.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import math
import random
import re
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from decimal import Decimal, InvalidOperation
from pathlib import Path
from statistics import mean

FIELDS = "source panel endpoint unit item method observed predicted".split()
NAMES = ("correct", "tied", "wrong")
METRICS = (
    "ordinary",
    "weighted",
    "loss",
    "reversed",
    "tie_rate",
    "choice_rate",
    "decided_error",
    "decided_loss",
)


def read(path, table=None):
    """Read an eight-column table only. Never interpret user input as a query."""
    path = Path(path).resolve(strict=True)
    if path.suffix.lower() == ".csv":
        if table:
            raise ValueError("--table is for database inputs only")
        with path.open(encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f)
            if sorted(reader.fieldnames or []) != sorted(FIELDS):
                raise ValueError(f"Expected exactly {FIELDS}")
            yield from reader
        return
    if not table or not re.fullmatch("[A-Za-z_][A-Za-z_0-9]*", table):
        raise ValueError("Provide a simple table name with --table")
    if path.suffix.lower() in (".db", ".sqlite", ".sqlite3"):
        db = sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)
        with closing(db):
            db.execute("PRAGMA trusted_schema=OFF")
            if not db.execute(
                "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (table,)
            ).fetchone():
                raise ValueError("Missing physical table")
            cur = db.execute(f'SELECT * FROM "{table}"')
            cols = [col[0] for col in cur.description]
            if sorted(cols) != sorted(FIELDS):
                raise ValueError(f"Expected exactly {FIELDS}")
            for row in cur:
                yield dict(zip(cols, row, strict=True))
    elif path.suffix.lower() == ".duckdb":
        import duckdb

        with duckdb.connect(
            str(path), read_only=True, config={"enable_external_access": "false"}
        ) as db:
            if not db.execute(
                "SELECT 1 FROM information_schema.tables "
                "WHERE table_schema='main' AND table_type='BASE TABLE' AND table_name=?",
                [table],
            ).fetchone():
                raise ValueError("Missing physical table")
            cur = db.execute(f'SELECT * FROM main."{table}"')
            cols = [col[0] for col in cur.description]
            if sorted(cols) != sorted(FIELDS):
                raise ValueError(f"Expected exactly {FIELDS}")
            while rows := cur.fetchmany(1000):
                for row in rows:
                    yield dict(zip(cols, row, strict=True))
    else:
        raise ValueError("Use CSV, SQLite or DuckDB")


def number(value):
    try:
        x = Decimal(str(value))
        if not x.is_finite() or not math.isfinite(float(x)) or (x and not float(x)):
            raise ValueError("Non-finite or out-of-range value")
        return x
    except InvalidOperation as exc:
        raise ValueError("Invalid number") from exc


def metrics(t):
    c, tie, w = (t[k] for k in NAMES)
    gc, gt, gw = (t["gap_" + k] for k in NAMES)
    n, g = c + tie + w, gc + gt + gw
    if not n:
        return dict.fromkeys(METRICS)
    if not math.isfinite(g) or g <= 0:
        raise ValueError("Invalid total gap")
    return dict(
        ordinary=(c + tie / 2) / n,
        weighted=(gc + gt / 2) / g,
        loss=(gw + gt / 2) / n,
        reversed=w / n,
        tie_rate=tie / n,
        choice_rate=(c + w) / n,
        decided_error=w / (c + w) if c + w else None,
        decided_loss=gw / (c + w) if c + w else None,
    )


def summarize(groups):
    """Combine disjoint source-level sufficient statistics for one method."""
    total = Counter()
    for g in groups:
        total.update(g)
    active = [metrics(t) for t in groups if sum(t[k] for k in NAMES)]
    macro = {}
    for key in METRICS:
        vals = [s[key] for s in active]
        macro[key] = mean(vals) if vals and None not in vals else None
    return dict(source_mean=macro, all_pairs=metrics(total))


def describe(t):
    n = sum(t[k] for k in NAMES)
    gap = sum(t["gap_" + k] for k in NAMES)
    return dict(
        items=t["items"],
        panels=t["panels"],
        measured_ties=t["measured_ties"],
        n_total=t["n_total"],
        n=n,
        pair_coverage=n / t["n_total"] if t["n_total"] else None,
        gap_coverage=gap / t["gap_total"] if t["gap_total"] else None,
    )


def paired_interval(diffs):
    """Paired source bootstrap, empirical left quantiles. Small source counts are exploratory."""
    n = len(diffs)
    if n < 2:
        return dict(estimate=mean(diffs) if n else None, lower=None, upper=None, draws=0)
    if n <= 7:
        freq = Counter()
        for idx in itertools.combinations_with_replacement(range(n), n):
            count = math.factorial(n) // math.prod(math.factorial(k) for k in Counter(idx).values())
            freq[math.fsum(diffs[i] for i in idx) / n] += count
        draws = n**n
    else:
        rng = random.Random(20261221)
        draws = 10000
        freq = Counter(math.fsum(rng.choices(diffs, k=n)) / n for _ in range(draws))

    def quantile(p):
        seen = 0
        for value, count in sorted(freq.items()):
            seen += count
            if seen >= math.ceil(p * draws):
                return value

    return dict(estimate=mean(diffs), lower=quantile(0.025), upper=quantile(0.975), draws=draws)


def evaluate(rows, lower=(), margin=0, tolerance=0, baseline=None):
    """Only match observations within a source/panel/endpoint/unit. Do not fit models."""
    margin, tolerance = number(margin), number(tolerance)
    if min(margin, tolerance) < 0:
        raise ValueError("Negative margin or tolerance")
    tasks = defaultdict(lambda: defaultdict(dict))
    methods = defaultdict(set)
    lower = set(lower)
    for i, r in enumerate(rows, 2):
        if set(r) != set(FIELDS) or any(x is None or not str(x).strip() for x in r.values()):
            raise ValueError(f"Missing or extra field on row {i}")
        src, panel, endpoint, unit, item, method = (str(r[k]).strip() for k in FIELDS[:6])
        task = endpoint, unit
        methods[task].add(method)
        items = tasks[task][src, panel]
        y, pred = number(r["observed"]), number(r["predicted"])
        obs, preds = items.setdefault(item, (y, {}))
        if obs != y or method in preds:
            raise ValueError(f"Inconsistent observation or duplicate on row {i}")
        preds[method] = -pred if method in lower else pred
    if not tasks or lower - set.union(*methods.values()):
        raise ValueError("Empty input or unknown reverse direction")
    if len(tasks) > 1 and (margin or tolerance):
        raise ValueError("Run nonzero thresholds separately for each endpoint and unit")
    result, sources, intervals = [], [], []
    for task, panels in sorted(tasks.items()):
        if baseline and baseline not in methods[task]:
            raise ValueError("Baseline missing from a task")
        meta = dict(endpoint=task[0], unit=task[1], margin=str(margin), tolerance=str(tolerance))
        counts = defaultdict(lambda: defaultdict(Counter))
        for (src, _), items in sorted(panels.items()):
            if any(set(p) != methods[task] for _, p in items.values()):
                raise ValueError(
                    f"Incomplete method matrix in {src}. Missing predictions cannot be ties"
                )
            for m in methods[task]:
                counts[m][src].update(items=len(items), panels=1)
            for (left, a), (right, b) in itertools.combinations(items.values(), 2):
                d = left - right
                for m in methods[task]:
                    t = counts[m][src]
                    if not d:
                        t["measured_ties"] += 1
                        continue
                    gap = abs(d)
                    t["n_total"] += 1
                    t["gap_total"] += float(gap)
                    if gap <= margin:
                        continue
                    delta = a[m] - b[m]
                    label = (
                        "tied"
                        if abs(delta) <= tolerance
                        else ("correct" if (d > 0) == (delta > 0) else "wrong")
                    )
                    t[label] += 1
                    t["gap_" + label] += float(gap)
        for m, groups in sorted(counts.items()):
            total = Counter()
            for src, t in sorted(groups.items()):
                total.update(t)
                sources.append(
                    dict(
                        **meta,
                        method=m,
                        direction="opposite" if m in lower else "same",
                        source=src,
                        **describe(t),
                        **{k: t[k] for k in NAMES},
                        **{"gap_" + k: t["gap_" + k] for k in NAMES},
                        **metrics(t),
                    )
                )
            active = sorted(s for s, t in groups.items() if describe(t)["n"])
            for agg, values in summarize(list(groups.values())).items():
                result.append(
                    dict(
                        **meta,
                        method=m,
                        direction="opposite" if m in lower else "same",
                        aggregation=agg,
                        sources=len(active),
                        sources_total=len(groups),
                        **describe(total),
                        **values,
                    )
                )
            if baseline and baseline != m:
                for key in ("ordinary", "weighted", "loss"):
                    diffs = [
                        (metrics(groups[s])[key] - metrics(counts[baseline][s])[key])
                        * (-1 if key == "loss" else 100)
                        for s in active
                    ]
                    intervals.append(
                        dict(
                            **meta,
                            method=m,
                            baseline=baseline,
                            metric=key,
                            sources=len(active),
                            **paired_interval(diffs),
                        )
                    )
    return result, sources, intervals


def write(path, rows):
    with Path(path).open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("out", type=Path, help="New directory only")
    p.add_argument("--table", help="Physical SQLite or DuckDB table")
    p.add_argument(
        "--lower",
        action="append",
        default=[],
        metavar="METHOD",
        help="Reverse this method if prediction runs opposite to observed. Repeat as needed",
    )
    p.add_argument(
        "--margin", default="0", help="Keep observed gaps strictly larger than this value"
    )
    p.add_argument(
        "--tolerance", default="0", help="Prediction differences at or below this are ties"
    )
    p.add_argument("--baseline", help="For paired source bootstrap of method gains")
    args = p.parse_args()
    outputs = evaluate(
        read(args.input, args.table), args.lower, args.margin, args.tolerance, args.baseline
    )
    args.out.mkdir(parents=True, exist_ok=False)
    for name, rows in zip(("summary", "sources", "intervals"), outputs, strict=True):
        if rows:
            write(args.out / f"{name}.csv", rows)


if __name__ == "__main__":
    main()
