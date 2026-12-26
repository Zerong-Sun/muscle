"""Join published outcome intervals only after checking the anonymous retrospective slate."""

import json
import sys
from collections import Counter, defaultdict
from statistics import mean

from replay import ARMS, HERE, check, dump, replay, rows, save, settings, sha

PICK_HASH = "e9347213e6af08fb4147b2e0b6194f4cc2e9d5c7344a74137a04462bb56d1754"


def index_measurements(data, ids):
    info = defaultdict(dict)
    values = defaultdict(dict)
    for r in data:
        p = r["protein"]
        batch = r["batch"]
        meta = tuple(r[k] for k in ("doi", "celsius", "ph", "hours"))
        check(info[p].setdefault(batch, meta) == meta, "protocol mismatch")
        key = (p, r["code"])
        check(batch not in values[key], "duplicate measurement")
        v = tuple(float(r[k]) for k in ["low", "mid", "high"])
        check(0 <= v[0] <= v[1] <= v[2] and abs(v[1] - (v[0] + v[2]) / 2) < 1e-7, "interval")
        values[key][batch] = v
    indexed = {}
    for (p, code), group in values.items():
        check(set(group) == set(info[p]), "partial coverage")
        if code in ids[p]:
            indexed[ids[p][code]] = group
    return info, indexed


def delta(before, after, values):
    if before not in values or after not in values:
        return None
    if before == after:
        return (0.0, 0.0, 0.0)
    a, b = values[before], values[after]
    check(a.keys() == b.keys(), "unmatched conditions")
    return tuple(round(mean(b[k][j] - a[k][2 - j] for k in b), 5) for j in range(3))


def classify(d):
    if d is None:
        return "missing"
    if d[2] < 0:
        return "lower"
    if d[0] > 0:
        return "higher"
    return "overlap"


def gapfields(d):
    return dict(
        zip(("low_pp", "mid_pp", "high_pp"), d if d is not None else ("",) * 3, strict=True)
    )


def recorded():
    d = {}
    for ln, r in enumerate(rows("alkali_dynamic/draws.csv"), 2):
        key = (r["protein"], r["scope"], int(r["seed"]), int(r["rep"]))
        check(key not in d, "duplicate draw")
        d[key] = (ln, r)
    return d


def xyn_coverage(tasks, ids, values):
    # Crosswalk from the archived figure panel and the independent reading ledger.
    labels = {"WT": "A", "T315S": "E"}
    mapped = {
        ids["XynR"][r["code"]]: labels[r["label"]]
        for r in rows("alkali_sampling/measurements.csv")
        if r["protein"] == "XynR" and r["label"] in labels
    }
    check(set(mapped) == set(ids["XynR"].values()), "figure labels")
    paper = [r for r in rows("paired_evidence/pairs.csv") if r["pair_id"] == "XynR-06"]
    readers = {
        (r["axis"], float(r["level"])): r
        for r in rows("phase1/reader_comparison.csv")
        if r["pair"] == "XynR-06"
    }
    out = []
    for task, p, _, _, selected in tasks:
        if p != "XynR":
            continue
        check(len(set(selected.values())) == 1, "shared selection changed")
        identifier = selected["original"]
        for r in paper:
            second = readers[r["axis"], float(r["level"])]
            col = "a_pct" if mapped[identifier] == "E" else "b_pct"
            prior = bool(r["prior_ref"])
            if prior:
                for key, arm in mapped.items():
                    expected = r["a_pct" if arm == "E" else "b_pct"]
                    check(next(iter(values[key].values()))[1] == float(expected), "anchor")
            out.append(
                dict(
                    task=task,
                    pair=r["pair_id"],
                    axis=r["axis"],
                    level=r["level"],
                    minutes=r["minutes"],
                    common_pick=identifier,
                    shared_historical_pct=r[col],
                    in_original_table=int(prior),
                    pair_reader_agreement=second["outcome"],
                    changed_pick=0,
                    selection_gap_pp=0,
                )
            )
    return out


def build():
    check(sha(HERE / "choices.csv") == PICK_HASH, "replay choices changed")
    rules, protocol = settings()
    tasks, ids, slates = replay()
    for name, s in slates.items():
        save(name, s, False)
    meta, values = index_measurements(rows("alkali_sampling/measurements.csv"), ids)
    lookup = recorded()
    omission = rows("phase3/omit_seed.csv")
    previous = {r["ref"]: r["outcome"] for r in rows("paired_evidence/replay_cases.csv")}
    effects = []
    conditions = []
    cases = []
    summary = {}
    gate = []
    ties = []
    tol = rules["numerical_tolerance"]
    for task, p, scope, slots, picks in tasks:
        s = summary.setdefault(scope, Counter())
        s["tasks"] += 1
        s["positions"] += len(slots)
        s["unique_union"] += len({r[a] for r in slots for a in ARMS})
        s["with_all_picks"] += int(all(v in values for v in picks.values()))
        for item in sorted(set(picks.values())):
            for batch, (doi, temp, ph, h) in meta[p].items():
                hit = values.get(item, {}).get(batch)
                conditions.append(
                    dict(
                        task=task,
                        replay_id=item,
                        arms=" ".join(a for a in ARMS if picks[a] == item),
                        batch=batch,
                        doi=doi,
                        temp_C=temp,
                        pH=ph,
                        hours=h,
                        historical_mid_pct=hit[1] if hit else "",
                        status="observed" if hit else "missing",
                    )
                )
                s["requested_cells"] += 1
                s["observed_cells"] += int(bool(hit))
        cells = [row for row in conditions if row["task"] == task]
        gate.append(
            dict(
                task=task,
                archived_arms=3,
                joint="posthoc",
                actual_prelocked_slates=0,
                archived_temp_levels=len({r["temp_C"] for r in cells}),
                archived_ph_levels=len({r["pH"] for r in cells}),
                historical_cells=len(cells),
                missing=sum(r["status"] == "missing" for r in cells),
                cost="unverified",
                prospective=0,
                eligible=0,
            )
        )
        for a in ARMS[:3]:
            freq = Counter(r[a] for r in slots)
            leaders = [k for k, v in freq.items() if v == max(freq.values())]
            check(picks[a] == leaders[0], "frequency tie")
            margins = sorted(freq.values(), reverse=True) + [0]
            alts = [delta(picks["original"], candidate, values) for candidate in leaders]
            ties.append(
                dict(
                    task=task,
                    arm=a,
                    leaders=len(leaders),
                    most=margins[0],
                    runner_up=margins[1],
                    all_observed=int(None not in alts),
                    min_possible_mid_pp=min(d[1] for d in alts) if None not in alts else "",
                    max_possible_mid_pp=max(d[1] for d in alts) if None not in alts else "",
                )
            )
        for r in slots:
            num, src = lookup.pop((p, scope, r["seed"], r["rep"]))
            check(r["order"] == src["order"], "order")
            for arm, name in zip(ARMS[:3], ("standard", "static", "dynamic"), strict=True):
                check(ids[p][src[name]] == r[arm], "ID drift")
                expected = src[name + "_pct"]
                if r[arm] in values:
                    check(
                        abs(mean(v[1] for v in values[r[arm]].values()) - float(expected)) < 1e-7,
                        "readout",
                    )
                else:
                    check(not expected, "unexpected readout")
            d = delta(r["original"], r["dynamic"], values)
            changed = r["original"] != r["dynamic"]
            ref = f"draws.csv:{num}"
            if d is None or (scope == "panel" and changed):
                expected = "missing_readout" if d is None else "lower" if d[1] < 0 else "higher"
                check(previous.pop(ref) == expected, "failure log")
            s["available"] += int(d is not None)
            s["changed"] += int(changed)
            s["unchanged_missing"] += int(not changed and d is None)
            s["raw_changed"] += r["raw_delta_flag"]
            s["direction_changed"] += r["direction_delta_flag"]
            s["masked_only"] += r["unmasked_direction_flag"] - r["direction_delta_flag"]
            s["prob_changed"] += int(r["dynamic_static_max_abs"] > 0)
            s["prob_over_tol"] += int(r["dynamic_static_max_abs"] > tol)
            s["vs_static_changed"] += int(r["dynamic"] != r["static"])
            s["score_no_output"] += int(r["raw_delta_flag"] and r["dynamic"] == r["static"])
            if changed:
                s["changed_" + classify(d)] += 1
            cases.append(
                dict(
                    task=task,
                    slot=r["slot"],
                    ref=ref,
                    raw_changed_same_output=int(
                        r["raw_delta_flag"] and r["dynamic"] == r["static"]
                    ),
                    dynamic_original_changed=int(changed),
                    status=classify(d) if changed or d is None else "same",
                    **gapfields(d),
                )
            )
        for left, right in protocol["ordered_tests"] + protocol["exploratory"]:
            d = delta(picks[right], picks[left], values)
            different = picks[left] != picks[right]
            name = left + "-" + right
            omit = {
                arm: {
                    row["omit_seed"]: row["replay_id"]
                    for row in omission
                    if row["task"] == task and row["arm"] == arm
                }
                for arm in (left, right)
            }
            check(len(omit[left]) == 4 and omit[left].keys() == omit[right].keys(), "omit")
            changed_seeds = sum(omit[left][seed] != omit[right][seed] for seed in omit[left])
            sets = {a: {r[a] for r in slots} for a in (left, right)}
            effect = dict(
                task=task,
                comparison=name,
                changed_positions=sum(r[left] != r[right] for r in slots),
                changed_set=int(sets[left] != sets[right]),
                pick_changed=int(different),
                omit_seed_changed_pairs=changed_seeds,
                status=classify(d) if different or d is None else "shared",
                **gapfields(d),
            )
            effects.append(effect)
            if name == "dynamic-original":
                s["set_changes"] += effect["changed_set"]
                s["pick_changes"] += int(different)
    check(not previous and not lookup, "unused slots")
    xyn = xyn_coverage(tasks, ids, values)
    for item in summary.values():
        item.setdefault("changed_missing", 0)
    for scope, counts in summary.items():
        check(
            counts["changed"]
            == sum(counts["changed_" + k] for k in ("higher", "lower", "overlap", "missing")),
            scope,
        )
        check(
            counts["positions"]
            == counts["available"] + counts["changed_missing"] + counts["unchanged_missing"],
            scope,
        )
    return {
        "eligibility.csv": dump(gate),
        "tie_audit.csv": dump(ties),
        "conditions.csv": dump(conditions),
        "contrasts.csv": dump(effects),
        "cases.csv": dump(cases),
        "cross_axis.csv": dump(xyn),
        "summary.json": json.dumps(
            dict(
                historical=summary,
                actual_prelocked_slates=0,
                formal_eligible_tasks=0,
                formal_outcome=None,
                release=False,
            ),
            indent=2,
            sort_keys=True,
        )
        + "\n",
    }


if __name__ == "__main__":
    for name, data in build().items():
        save(name, data, "--write" in sys.argv)
        print(name, "OK")
