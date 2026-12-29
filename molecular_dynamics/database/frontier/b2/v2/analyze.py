"""After both freezes, replay per-policy costs and match identical buffered contacts."""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from select_checks import load_panel, sample, selections
from setup_b2 import DESIGN, INPUT, INT, RESULT, P, check, combinations, digest, read, table

# isort: split
import accuracy
from evaluate_b2 import slot_cost
from survival import indicators
from validate_b2 import replicated


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def bootstrap(delta, families):
    """Resample whole families, then paired seeds. Keep sister domains together."""
    rng = np.random.default_rng(P["bootstrap_seed"])
    groups = sorted(set(families))
    blocks = [np.flatnonzero(np.array(families) == g) for g in groups]
    totals = np.stack([delta[idx].sum(0) for idx in blocks])
    ids = rng.integers(len(groups), size=(P["bootstrap_repeats"], len(groups)))
    seeds = rng.integers(delta.shape[1], size=(*ids.shape, delta.shape[1]))
    num = totals[ids[:, :, None], seeds].sum((1, 2))
    den = np.array([len(idx) for idx in blocks])[ids].sum(1) * delta.shape[1]
    return np.quantile(num / den, [0.025, 0.975])


def summarize(budget, fam):
    out = []
    for pol in DESIGN["policies"]:
        for limit in [P["main_budget_s"], *P["other_budgets_s"], "all"]:
            records = [r for r in budget if r["policy"] == pol and r["cap_s"] == limit]
            tag = dict(policy=pol, cap_s=limit)
            series = []
            for arm in P["arms"]:
                data = [r for r in records if r["arm"] == arm]
                for k in ("completed", "retained", "same_group", "large", "adjusted_large"):
                    tag[f"{arm}_{k}"] = sum(r[k] for r in data)
                tag[f"{arm}_s"] = sum(r["spent_s"] for r in data)
                tag[f"{arm}_families"] = len({fam[r["domain"]] for r in data if r["large"]})
                counts = {(r["domain"], r["seed"]): r["large"] for r in data}
                series.append(
                    np.array([[counts[n, s] for s in DESIGN["seeds"]] for n in DESIGN["domains"]])
                )
            delta = series[1] - series[0]
            lower, upper = bootstrap(delta, [fam[n] for n in DESIGN["domains"]])
            d = delta.sum(1)
            worst = int(d.argmin())
            tag.update(
                mean_delta=float(delta.mean()),
                ci_low=float(lower),
                ci_high=float(upper),
                worst_domain=DESIGN["domains"][worst],
                worst_delta_two_seeds=int(d[worst]),
                adopt=int(lower > 0 and tag["scaled_families"] >= tag["fixed_families"]),
            )
            out.append(tag)
    return out


def budget_rows(tag, slots, setup):
    """Stop at the first unaffordable slot. A survivor incurs both launch costs."""
    for cap in [P["main_budget_s"], *P["other_budgets_s"], "all"]:
        valid = [r for r in slots if cap == "all" or r["cumulative_s"] <= cap]

        def distinct(key, adjusted=False, valid=valid):
            return len(
                {r["placed_sha256"] for r in valid if r[key] and (not adjusted or r["adjusted"])}
            )

        yield dict(
            **tag,
            cap_s=cap,
            setup_s=setup,
            completed=len(valid),
            spent_s=valid[-1]["cumulative_s"] if valid else min(setup, cap),
            retained=distinct("kept_group"),
            same_group=distinct("same_group"),
            large=distinct("large"),
            adjusted_large=distinct("large", True),
        )


def checks(root, base, raw, paths, case, steps):
    i = case["id"]
    k = case["index"]
    placed, frames, _ = paths[i]
    original = np.concatenate(([raw[i], placed], sample(frames, steps)[-3:]))
    reps = []
    total = 0.0
    for rep in (1, 2):
        file = root / "challenge" / f"case_{k:03d}_{rep}"
        entry = read(file.with_suffix(".json"))
        total += entry["wall_s"]
        if entry["error"]:
            return dict(same_group=0, large=0, case=k, restart_s=total, error=entry["error"])
        with np.load(file.with_suffix(".npz")) as data:
            reps.append(data["ca_xyz"])
    return dict(
        replicated(base, original, reps, P["restart_steps"]), case=k, restart_s=total, error=""
    )


def inventory(root, n, s, arm, base, updated, data):
    choices = root / f"{n}_{s}"
    trial = read(choices / f"{arm}.json")
    parent = INPUT / f"{n}_{s}_mixed"
    prior = read(parent / "picks.json")["info"]
    tag = dict(domain=n, seed=s, arm=arm)
    if arm == "fixed":
        with np.load(parent / "pool.npz") as a:
            raw = a["ca_xyz"]
    else:
        raw = updated
    last = {r["id"]: r for r in trial["trials"]}
    data["attempts"].extend(dict(**tag, **r) for r in trial["trials"])
    for i, (r, stats) in enumerate(zip(prior, indicators(base, raw), strict=True)):
        fit = i in trial["updated"]
        eligible = r["eligible"] or fit
        reason = "" if eligible else r["rejection_reason"]
        if not eligible and i in last:
            reason = "exhausted"
        selected = [p["policy"] for p in trial["selected"] if p["id"] == i]
        rec = dict(
            **tag,
            id=i,
            method=r["method"],
            adjusted=int(fit),
            fraction=last[i]["fraction"] if fit else 1.0,
            eligible=int(eligible),
            original_rejection=r["rejection_reason"],
            last_failure=last.get(i, {}).get("reason", ""),
            selected=" ".join(selected),
            loss=reason or ("" if selected else "no_slot"),
            **stats,
        )
        data["candidates"].append(rec)
        if rec["loss"]:
            data["rejections"].append(rec)
    return raw


def analyze(root=RESULT, dest=RESULT):
    for name in ("frozen.json", "physical.json", "challenge/locked.json"):
        check(root / name)
    plan = read(root / "challenge/plan.json")
    assert plan["source"] == digest(root / "selections.csv")
    assert P == read(root / "protocol.json")
    cases = {
        (r["domain"], r["seed"], r["id"]): dict(r, index=k) for k, r in enumerate(plan["branches"])
    }
    selection = selections(root)
    assert set(cases) == {(r["domain"], r["seed"], r["id"]) for r in selection if r["kept_group"]}
    prep = {
        r["domain"]: float(r["process_s"])
        for r in rows(INT / "results/controls.csv")
        if r["op"] == "prep"
    }
    family = {r["root_id"]: r["superfamily"] for r in rows(INT.parent / "a2/v1/classification.csv")}
    data = defaultdict(list)
    for n, s in combinations():
        folder = root / f"{n}_{s}_paired"
        base, updated, _, paths = load_panel(root, n, s)
        timing = read(root / f"{n}_{s}" / "timing.json")
        for arm in P["arms"]:
            raw = inventory(root, n, s, arm, base, updated, data)
            cost = timing[arm]
            generation = sum(
                cost.get(k, 0.0) for k in ("refit_s", "selection_s", "write_s", "source_s")
            )
            context = read(folder / "physical.json")["setup_s"]
            startup = prep[n] + generation + context
            for pol in DESIGN["policies"]:
                tag = dict(domain=n, seed=s, family=family[n], arm=arm, policy=pol)
                group = [
                    r
                    for r in selection
                    if all(r[k] == tag[k] for k in ("domain", "seed", "arm", "policy"))
                ]
                assert [r["rank"] for r in group] == list(range(1, len(group) + 1))
                charge = startup
                init = True
                full = []
                samples = []
                for r in group:
                    i = r["id"]
                    time = slot_cost(read(folder / f"md_{i:02d}.json"), r["steps"])
                    setup = 0.0
                    rec = dict(same_group=0, large=0, restart_s=0.0, case=None)
                    if r["kept_group"]:
                        if init:
                            setup = sum(
                                read(root / "challenge" / f"{n}_{rep}.json")["setup_s"]
                                for rep in (1, 2)
                            )
                            init = False
                        rec = checks(root, base, raw, paths, cases[n, s, i], r["steps"])
                    charge += time + setup + rec["restart_s"]
                    full.append(
                        dict(
                            r,
                            **rec,
                            prep_input_s=prep[n],
                            generation_s=generation,
                            context_s=context,
                            slot_s=time,
                            restart_setup_s=setup,
                            cumulative_s=charge,
                        )
                    )
                    placed, frames, _ = paths[i]
                    samples.append((raw[i], placed, sample(frames, r["steps"])))
                data["costs"].extend(full)
                data["budgets"].extend(budget_rows(tag, full, startup))
                scores = accuracy.score(n, *map(np.stack, zip(*samples, strict=True)))
                data["accuracy"].extend(dict(**tag, pool=arm, **r) for r in scores)
    data["domains"] = accuracy.summarize(data["accuracy"])
    data["comparison"] = summarize(data["budgets"], family)
    summarize_stages(data)
    for name, records in data.items():
        table(dest / f"{name}.csv", records)
    print({n: len(items) for n, items in data.items()})
    return data


def summarize_stages(data):
    for arm in P["arms"]:
        sub = [r for r in data["candidates"] if r["arm"] == arm]
        for method in ["all", *sorted({r["method"] for r in sub})]:
            pool = [r for r in sub if method in ("all", r["method"])]
            for pol in DESIGN["policies"]:
                selected = [
                    r
                    for r in data["costs"]
                    if r["arm"] == arm and r["policy"] == pol and method in ("all", r["method"])
                ]
                data["funnel"].append(
                    dict(
                        arm=arm,
                        method=method,
                        policy=pol,
                        generated=len(pool),
                        eligible=sum(r["eligible"] for r in pool),
                        raw_groups=sum(r["group"] for r in pool),
                        eligible_groups=sum(r["group"] * r["eligible"] for r in pool),
                        slots=len(selected),
                        selected_groups=sum(r["raw_group"] for r in selected),
                        **{
                            k: sum(r[k] for r in selected)
                            for k in (
                                "prepared_group",
                                "kept_group",
                                "large_kept_group",
                                "same_group",
                                "large",
                            )
                        },
                        adjusted_large=sum(r["large"] * r["adjusted"] for r in selected),
                    )
                )
    by_case = defaultdict(list)
    for r in data["costs"]:
        if r["kept_group"]:
            by_case[r["case"], r["steps"]].append(r)
    for (k, _steps), matches in sorted(by_case.items()):
        r = matches[0]
        assert len({(s["placed_sha256"], s["pair_ids"]) for s in matches}) == 1
        data["reviews"].append(
            dict(
                **{
                    key: r[key]
                    for key in (
                        "case",
                        "domain",
                        "seed",
                        "id",
                        "method",
                        "adjusted",
                        "steps",
                        "placed_sha256",
                        "same_group",
                        "large",
                        "pair_ids",
                        "min_max_shift_nm",
                        "min_rmsd_nm",
                    )
                },
                uses=" ".join(sorted(s["arm"] + "/" + s["policy"] for s in matches)),
                placed=f"{r['domain']}_{r['seed']}_paired/md_{r['id']:02d}.npz",
                restart_1=f"challenge/case_{k:03d}_1.npz",
                restart_2=f"challenge/case_{k:03d}_2.npz",
            )
        )
    accepted = defaultdict(list)
    for r in data["reviews"]:
        if r["same_group"]:
            accepted[r["domain"], r["placed_sha256"]].append(r)
    for records in accepted.values():
        # Keep the longer passing window and link all others through reviews.csv.
        rec = max(records, key=lambda r: r["steps"])
        data["handoff"].append(
            dict(
                rec,
                passing_cases=" ".join(f"{r['case']}/{r['steps']}" for r in records),
                structure_only=1,
                large_in_any_window=max(r["large"] for r in records),
            )
        )


if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else RESULT
    analyze(out, out)
