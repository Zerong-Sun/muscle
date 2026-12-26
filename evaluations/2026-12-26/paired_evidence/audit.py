"""Reconcile archived comparisons and transcribed figures. No model or network required."""

import argparse
import csv
import io
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
EVAL = HERE.parents[1]
OLD = EVAL / "2026-12-16/single_substitution"
EXT = EVAL / "2026-12-25/alkali_external"
RANK = EVAL / "2026-12-25/alkali_weighting"
DRAWS = HERE.parent / "alkali_dynamic/draws.csv"
# Fig 4 panel letters in archival construct-ID order, also used for Fig 2.
PANELS = {"XynR": "DE DC DA DB EC EA EB CA CB AB".split(), "XynA": ["DC", "DA", "DB"]}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def table(rows):
    out = io.StringIO()
    w = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return out.getvalue()


def group(rows, *fields):
    d = defaultdict(list)
    for r in rows:
        d[tuple(r[x] for x in fields)].append(r)
    return d


def need(condition, message):
    if not condition:
        raise ValueError(message)


def historic(sources):
    folds = [r for r in read(RANK / "folds.csv") if r["mode"] == "paper"]
    by_id = {(r["a"], r["b"]): r for r in folds}
    raw, names, held = {}, defaultdict(set), set()
    for path in (OLD / "single.csv", OLD / "excluded.csv", EXT / "comparisons.csv"):
        for n, r in enumerate(read(path), 2):
            if r.get("differences", "1") != "1" or r.get("run", "main") != "main":
                continue
            if "construct_a" in r:
                paper = next(s for s, v in sources.items() if v["doi"] == r["study_id"])
                held.add(r["holdout_group"])
                a, b = r["construct_a"], r["construct_b"]
            else:
                paper = r["paper"]
                a, b = r["pair"].split("|")
            pair = "|".join(sorted([a, b]))
            names[paper].add(pair)
            raw[path.name, str(n)] = (paper, pair, 1 if a < b else -1, r)
    ledger = []
    for c in read(HERE / "conditions.csv"):
        file_id = (c["file"], c["line"])
        paper, pair, orientation, r = raw.pop(file_id)
        num = sorted(names[paper]).index(pair) + 1
        pid = f"{paper}-{num:02}"
        loc = ":".join(file_id)
        truth = int(r["direction"]) * orientation
        need(paper == c["source"] and bool(truth) == (float(c["min_gap_pp"]) > 0), loc)
        pred = ""
        state = "unresolved"
        if truth:
            fold = by_id.pop((r["obs_a"], r["obs_b"]))
            need(
                fold["pair"] == pair
                and fold["paper"] == paper
                and int(fold["truth"]) == int(r["direction"]),
                loc,
            )
            need(
                float(fold["temperature"]) == float(c["temp_C"])
                and float(fold["ph"]) == float(c["pH"]),
                loc,
            )
            pred = truth * (2 * float(fold["temp"]) - 1)
            need(pred in (-1, 0, 1), loc)
            state = "hit" if pred == truth else ("tie" if not pred else "miss")
        ledger.append(
            dict(
                pair_id=pid,
                ref=loc,
                source=paper,
                group=sources[paper]["group"],
                arms=PANELS[paper][num - 1] if paper in PANELS else "",
                pH=c["pH"],
                temp_C=c["temp_C"],
                minutes=c["minutes"],
                buffer=c["buffer_if_logged"],
                min_gap_pp=c["min_gap_pp"],
                observed=truth,
                temp_vote=pred,
                state=state,
            )
        )
    need(not raw and not by_id and len(ledger) == 106, "Archive coverage changed")
    ph_pairs, switches, predicted, buffer_matches = set(), set(), set(), set()
    evidence = []
    for (pid, _, _), rs in group(
        [r for r in ledger if r["observed"]], "pair_id", "minutes", "temp_C"
    ).items():
        for a, b in combinations(rs, 2):
            if a["pH"] == b["pH"]:
                continue
            ph_pairs.add(pid)
            if a["observed"] != b["observed"]:
                switches.add(pid)
                same = a["buffer"] == b["buffer"] != "-"
                first, second = sorted([a, b], key=lambda r: float(r["pH"]))
                evidence.append(
                    dict(
                        pair_id=pid,
                        low_ph=first["pH"],
                        high_ph=second["pH"],
                        low_ref=first["ref"],
                        high_ref=second["ref"],
                        low_buffer=first["buffer"],
                        high_buffer=second["buffer"],
                        same_buffer_confirmed=int(same),
                        low_min_gap_pp=first["min_gap_pp"],
                        high_min_gap_pp=second["min_gap_pp"],
                    )
                )
                if same:
                    buffer_matches.add(pid)
            if a["temp_vote"] * b["temp_vote"] < 0:
                predicted.add(pid)
    dec = [r for r in ledger if r["observed"]]
    info = dict(
        rows=len(ledger),
        states=Counter(r["state"] for r in ledger),
        sources=len(names),
        old_holdouts=len(held),
        coarse_groups=len(group(ledger, "group")),
        pairs=len(group(ledger, "pair_id")),
        decidable_pairs=len(group(dec, "pair_id")),
        multitemp_pairs=sum(
            len(group(g, "temp_C")) > 1 for g in group(dec, "pair_id", "pH", "minutes").values()
        ),
        multiph_pairs=sorted(ph_pairs),
        switches=sorted(switches),
        predicted_switches=sorted(predicted),
        switches_with_recorded_same_buffer=sorted(buffer_matches),
    )
    return ledger, info, evidence


def transcribe():
    points = {}
    for trace in read(HERE / "traces.csv"):
        s, arm, axis = trace["source"], trace["arm"], trace["axis"]
        y0, y100 = float(trace["zero_y"]), float(trace["full_y"])
        levels = trace["levels"].split()
        for level, x, y in zip(levels, trace["x_px"].split(), trace["y_px"].split(), strict=True):
            approx = round(100 * (y0 - float(y)) / (y0 - y100))
            exact = trace["text_last"] if level == levels[-1] else ""
            need(not exact or (s, axis, level) == ("XynR", "pH", "11"), "Unexpected overlap")
            key = (s, arm, axis, level)
            need(key not in points and axis in ("pH", "temp_C"), key)
            ph, t = (level, trace["fixed_value"]) if axis == "pH" else (trace["fixed_value"], level)
            points[key] = dict(
                source=s,
                arm=arm,
                axis=axis,
                level=level,
                pH=ph,
                temp_C=t,
                minutes=trace["minutes"],
                figure=trace["figure"],
                x_px=x,
                y_px=y,
                graph_pct=approx,
                reported_pct=exact,
                used_pct=int(exact) if exact else approx,
            )
    return list(points.values())


def paired(points, ledger, sources):
    old = {r["pair_id"]: r for r in ledger if r["arms"]}
    links = {pid: r["arms"] for pid, r in old.items()}
    links.update(
        {"Mtx-01": "AB", "Mtx-02": "AC", "Mtx-03": "AD", "BaxA-01": "AB", "BglTM-01": "AB"}
    )
    rows = []
    for (s, axis, level), g in group(points, "source", "axis", "level").items():
        arms = {r["arm"]: r for r in g}
        for pid, ab in links.items():
            if pid.split("-")[0] != s or not set(ab) <= arms.keys():
                continue
            a, b = [arms[k] for k in ab]
            need(all(a[k] == b[k] for k in ("minutes", "pH", "temp_C")), pid)
            overlap = bool(a["reported_pct"])
            gap = a["used_pct"] - b["used_pct"]
            if overlap:
                need(
                    b["reported_pct"]
                    and abs(gap) == float(old[pid]["min_gap_pp"])
                    and (gap > 0) - (gap < 0) == old[pid]["observed"],
                    pid,
                )
            rows.append(
                dict(
                    pair_id=pid,
                    arms=ab,
                    axis=axis,
                    level=level,
                    pH=a["pH"],
                    temp_C=a["temp_C"],
                    minutes=a["minutes"],
                    figures=a["figure"] + "+" + b["figure"],
                    a_pct=a["used_pct"],
                    b_pct=b["used_pct"],
                    gap_pp=gap,
                    separated_3pp=int(abs(gap) > 6),
                    prior_ref=old[pid]["ref"] if overlap else "",
                    scope=sources[s]["decision"],
                )
            )
    coverage = []
    for (pid,), g in sorted(group(rows, "pair_id").items()):
        item = dict(pair_id=pid, arms=g[0]["arms"], scope=g[0]["scope"])
        for axis, fixed in [("pH", "temp_C"), ("temp_C", "pH")]:
            subset = [r for r in g if r["axis"] == axis]
            need(len(group(subset, fixed, "minutes")) <= 1, pid)
            need(len(subset) == len(group(subset, "level")), pid)
            levels = sorted(subset, key=lambda r: float(r["level"]))
            item[axis + "_levels"] = " ".join(r["level"] for r in levels)
            item[axis + "_n"] = len(levels)
            # Descriptive first-to-last contrast, not the largest post hoc change.
            item[axis + "_endpoint_change_pp"] = (
                levels[-1]["gap_pp"] - levels[0]["gap_pp"] if len(levels) > 1 else ""
            )
            for margin in (2, 3, 5):
                clear = [r["gap_pp"] for r in levels if abs(r["gap_pp"]) > 2 * margin]
                item[f"{axis}_clear_{margin}"] = len(clear)
                if margin == 3:
                    item[f"{axis}_opposite_3pp"] = int(bool(clear) and min(clear) < 0 < max(clear))
        coverage.append(item)
    info = {}
    for (scope,), g in group(coverage, "scope").items():
        selected = [r for r in rows if r["scope"] == scope]
        stats = dict(
            pairs=len(g),
            comparisons=len(selected),
            reused=sum(bool(r["prior_ref"]) for r in selected),
            ph=sum(r["axis"] == "pH" for r in selected),
            heat=sum(r["axis"] == "temp_C" for r in selected),
        )
        for axis in ("pH", "temp_C"):
            stats[axis + "_opposite_3pp"] = [r["pair_id"] for r in g if r[axis + "_opposite_3pp"]]
        for m in ("n", "clear_2", "clear_3", "clear_5"):
            stats["both_" + m] = [
                r["pair_id"] for r in g if min(r["pH_" + m], r["temp_C_" + m]) >= 2
            ]
        info[scope] = stats
    return rows, coverage, info


def original_coverage(ledger, rows, baseline):
    """Count each original pair once. Keep historical and graph labels separate."""
    result = []
    for (pid,), hist in sorted(group(ledger, "pair_id").items()):
        extra = [r for r in rows if r["pair_id"] == pid]
        dec = sum(bool(r["observed"]) for r in hist)

        clear_levels = {
            axis: {r["level"] for r in extra if r["axis"] == axis and r["separated_3pp"]}
            for axis in ("temp_C", "pH")
        }
        ph = int(pid in baseline["multiph_pairs"] or len(clear_levels["pH"]) >= 2)
        heat = int(len(clear_levels["temp_C"]) >= 2)
        status = (
            "no_old_direction"
            if not dec
            else "both"
            if ph and heat
            else "ph_only"
            if ph
            else "heat_only"
            if heat
            else "neither"
        )
        result.append(
            dict(
                pair_id=pid,
                source=hist[0]["source"],
                group=hist[0]["group"],
                old_rows=len(hist),
                old_decidable=dec,
                old_multipH=int(pid in baseline["multiph_pairs"]),
                old_switch=int(pid in baseline["switches"]),
                added_rows=sum(not r["prior_ref"] for r in extra),
                new_heat_levels=len({r["level"] for r in extra if r["axis"] == "temp_C"}),
                multi_ph=ph,
                multi_temp=heat,
                status=status,
            )
        )
    return result


def replay():
    draws = read(DRAWS)
    failures = []
    counts = Counter()
    for i, r in enumerate(draws, 2):
        counts[r["scope"]] += 1
        if r["static"] != r["dynamic"]:
            counts["dynamic_differs_from_static"] += 1
        if r["scope"] == "open":
            if all(r[m + "_pct"] for m in ("standard", "static", "dynamic")):
                counts["open_measured"] += 1
                continue
            outcome = "missing_readout"
        elif r["standard"] != r["dynamic"]:
            delta = float(r["dynamic_pct"]) - float(r["standard_pct"])
            outcome = "lower" if delta < 0 else ("higher" if delta > 0 else "unchanged")
        else:
            continue
        counts[outcome] += 1
        failures.append(
            dict(ref=f"draws.csv:{i}", source=r["protein"], scope=r["scope"], outcome=outcome)
        )
    return failures, dict(counts, dynamic_differs_from_static=counts["dynamic_differs_from_static"])


def build():
    sources = {r["source"]: r for r in read(HERE / "sources.csv")}
    need(
        len(sources) == len(set(r["doi"].lower() for r in sources.values())) == 14,
        "Source mismatch",
    )
    ledger, baseline, switches = historic(sources)
    points = transcribe()
    rows, coverage, extra = paired(points, ledger, sources)
    draws, replayed = replay()
    gaps = original_coverage(ledger, rows, baseline)
    summary = dict(
        exploratory_original_pairs_with_multiple_ph=sum(r["multi_ph"] for r in gaps),
        original_pair_status=Counter(r["status"] for r in gaps),
        reviewed_sources=len(sources),
        confirmation_status=Counter(r["confirmation_status"] for r in sources.values()),
        decisions=Counter(r["decision"] for r in sources.values()),
        historical=baseline,
        transcribed_readings=len(points),
        paired_rows=len(rows),
        added_vs_baseline=sum(not r["prior_ref"] for r in rows),
        added_ph=sum(not r["prior_ref"] and r["axis"] == "pH" for r in rows),
        added_temperatures=sum(r["axis"] == "temp_C" for r in rows),
        reused_rows=sum(bool(r["prior_ref"]) for r in rows),
        extensions=extra,
        replay=replayed,
    )
    return {
        "historical.csv": table(ledger),
        "gaps.csv": table(gaps),
        "switches.csv": table(switches),
        "readings.csv": table(points),
        "pairs.csv": table(rows),
        "coverage.csv": table(coverage),
        "replay_cases.csv": table(draws),
        "summary.json": json.dumps(summary, indent=2, sort_keys=True) + "\n",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="Regenerate derived files instead of checking them"
    )
    args = parser.parse_args()
    for name, data in build().items():
        path = HERE / name
        if args.write:
            path.write_text(data, encoding="utf-8")
        else:
            need(path.read_text(encoding="utf-8") == data, f"Out of date: {name}")
        print(name, "OK")
