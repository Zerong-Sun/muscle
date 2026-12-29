"""Score the locked all-atom panels offline. No simulation, retries or reselection."""

import csv
import sys
from collections import defaultdict
from pathlib import Path
from time import perf_counter, process_time

import accuracy
import handoff
import numpy as np
import pyarrow
from common import DESIGN as D
from common import HERE, INT, check, read, runs, stamp, table
from shortlist import changes
from survival import contacts_string, indicators, track


def records(name):
    with (INT / "results" / name).open() as f:
        return list(csv.DictReader(f))


def history(domain):
    """Previous 96 production jobs except Villin. Prep is charged separately."""
    prep = next(
        float(r["process_s"])
        for r in records("controls.csv")
        if r["domain"] == domain and r["op"] == "prep"
    )
    spent = sum(
        float(r["process_s"])
        for r in records("costs.csv")
        if r["domain"] == domain and not r["op"].startswith("cross")
    )
    pairs = np.array(
        [
            (int(r["i"]) - 1, int(r["j"]) - 1)
            for r in records("transfer.csv")
            if r["target"] == "long" and r["domain"] == domain
        ]
    ).T
    return prep, spent, pairs


def ids(rows, field):
    return {(r["domain"], x) for r in rows for x in r[field].split()}


def sample_slot(frames, steps):
    """Take equally spaced post-step samples including the requested endpoint."""
    end = steps // D["sample_stride"]
    stride, extra = divmod(end, D["frames_per_slot"])
    if extra or not stride or end > len(frames) or steps % D["sample_stride"]:
        raise ValueError("Invalid slot length")
    return frames[stride - 1 : end : stride]


def slot_cost(path, steps):
    # Charge the whole file write/check even when using just the 100-step prefix.
    extra = 0.0
    if path["steps"] > steps:
        extra = path["through_200_s"] - path["through_100_s"]
    return path["wall_s"] - extra


def charge(rows, costs):
    cap = min(c["full_s"] for c in costs)
    for c in costs:
        subset = [r for r in rows if r["policy"] == c["policy"]]
        within = [r for r in subset if r["cumulative_s"] <= cap + 1e-9]
        for r in subset:
            r["within_cap"] = int(r["cumulative_s"] <= cap + 1e-9)
        c.update(
            cap_s=cap,
            slots_at_cap=len(within),
            completed_s=within[-1]["cumulative_s"] if within else c["fixed_s"],
            kept_at_cap=sum(r["kept_group"] for r in within),
            large_at_cap=sum(r["large_kept_group"] for r in within),
            kept_full=sum(r["kept_group"] for r in subset),
            large_full=sum(r["large_kept_group"] for r in subset),
        )


def panel(folder, tag, tables):
    check(folder / "frozen.json")
    plan, phys, generation = [
        read(folder / (key + ".json")) for key in ("picks", "physical", "generation")
    ]
    n = tag["domain"]
    prep, prior, old = history(n)
    with np.load(HERE / "inputs" / (n + ".npz")) as initial:
        ca = initial["ca"]
        base = initial["x0"][ca]
    with np.load(folder / "pool.npz") as z:
        raw, gaps = z["ca_xyz"], z["gaps"]
        np.testing.assert_array_equal(z["ca"], ca)
    paths = {i: read(folder / f"md_{i:02d}.json") for i in phys["ids"]}
    frames = {}
    for i, path in paths.items():
        tables["paths"].append(dict(**tag, **path))
        if path["steps"]:
            with np.load(folder / f"md_{i:02d}.npz") as z:
                frames[i] = (z["placed"][ca], z["ca_xyz"])
    valid = np.array([r["eligible"] for r in plan["info"]])
    marks = indicators(base, raw)
    old_flip = changes(raw, base, old)
    for r, m, mask in zip(plan["info"], marks, old_flip, strict=True):
        i = r["id"]
        candidate = dict(
            **tag, **r, **m, selected_any=i in paths, historical_raw_ids=contacts_string(old, mask)
        )
        tables["candidates"].append(candidate)
        if i not in paths or paths[i]["error"]:
            tables["rejections"].append(
                dict(
                    **tag,
                    id=i,
                    method=r["method"],
                    stage="geometry" if not valid[i] else "quota" if i not in paths else "md",
                    reason=r["rejection_reason"]
                    or ("not_selected" if i not in paths else paths[i]["error"]),
                )
            )
    rows, costs = [], []
    # Include full generation/screen and write. Remove measured time of other policies.
    common = generation["total_s"] - sum(generation["choose_s"].values()) + phys["setup_s"] + prep
    prior = prior if tag["pool"] == "cross" else 0.0
    for policy, (nr, ne) in D["policies"].items():
        key = dict(**tag, policy=policy)
        picks = [p for p in plan["selected"] if p["policy"] == policy]
        assert len(picks) == nr + ne and sum(p["steps"] for p in picks) == D["steps_total"]
        fixed = common + generation["choose_s"][policy]
        t = fixed
        starts, placed, md = [], [], []
        for p in picks:
            i = p["id"]
            step = p["steps"]
            path = paths[i]
            use = slot_cost(path, step)
            t += use
            slot = dict(**tag, **p, method=plan["info"][i]["method"], slot_s=use, cumulative_s=t)
            if path["error"]:
                rows.append(
                    dict(
                        **slot,
                        loss="md_failure",
                        raw_group=marks[i]["group"],
                        prepared_group=0,
                        kept_group=0,
                        large_kept_group=0,
                        both=0,
                        distant=0,
                        historical_raw_ids=contacts_string(old, old_flip[i]),
                        historical_prepared_ids="",
                        historical_kept_ids="",
                        historical_any_ids="",
                        target_kept_ids="",
                        internal_kept_ids="",
                    )
                )
                continue
            position, all_frames = frames[i]
            # Sample at matching fractions of the slot, ending at its own endpoint.
            final = sample_slot(all_frames, step)
            starts.append(raw[i])
            placed.append(position)
            md.append(final)
            metrics = track(
                base,
                raw[i],
                position,
                final,
                old,
                gaps,
                0.0 if tag["pool"] == "cross" else D["margin_nm"],
            )
            rows.append(dict(**slot, **metrics))
        if len(md) == nr + ne:
            for s in accuracy.score(n, starts, placed, md):
                tables["accuracy"].append(dict(**key, **s))
        costs.append(
            dict(
                **key,
                slots=len(picks),
                steps=sum(min(p["steps"], paths[p["id"]]["steps"]) for p in picks),
                prep_s=prep,
                generation_s=fixed - prep - phys["setup_s"],
                context_s=phys["setup_s"],
                fixed_s=fixed,
                charged_paths_s=t - fixed,
                full_s=t,
                extra_history_s=prior if ne else 0.0,
                cold_with_history_s=t + (prior if ne else 0.0),
            )
        )
    charge(rows, costs)
    tables["selections"].extend(rows)
    tables["costs"].extend(costs)
    tables["runs"].append(
        dict(
            **tag,
            eligible=int(valid.sum()),
            unique_paths=len(paths),
            steps=sum(r["steps"] for r in paths.values()),
            errors=sum(bool(r["error"]) for r in paths.values()),
            generation_s=generation["total_s"],
            generation_cpu_s=generation["cpu_s"],
            physical_s=phys["total_s"],
            physical_cpu_s=phys["cpu_s"],
            **{k: generation[k] for k in ("build_screen_s", "rank_s", "gap_s", "write_s")},
        )
    )


def aggregate(tables):
    tables["domains"] = accuracy.summarize(tables["accuracy"])
    for pool in D["pools"]:
        candidates = [r for r in tables["candidates"] if r["pool"] == pool]
        for method in sorted({r["method"] for r in candidates}):
            sub = [r for r in candidates if r["method"] == method]
            eligible = [r for r in sub if r["eligible"]]
            tables["generators"].append(
                dict(
                    pool=pool,
                    method=method,
                    total=len(sub),
                    eligible=len(eligible),
                    selected_any=sum(r["selected_any"] for r in sub),
                    large=sum(r["large"] for r in sub),
                    eligible_large=sum(r["large"] for r in eligible),
                    groups=sum(r["group"] for r in sub),
                    eligible_groups=sum(r["group"] for r in eligible),
                )
            )
        for policy in D["policies"]:

            def group(name, pool=pool, policy=policy):
                return [r for r in tables[name] if r["pool"] == pool and r["policy"] == policy]

            slots = group("selections")
            within = [s for s in slots if s["within_cap"]]
            costs = group("costs")
            elig = [c for c in candidates if c["eligible"]]
            group_counts = [
                sum(c["group"] for c in candidates),
                sum(c["group"] for c in elig),
                *[sum(s[k] for s in slots) for k in ("raw_group", "prepared_group", "kept_group")],
            ]
            old_counts = [len(ids(sub, "historical_raw_ids")) for sub in [candidates, elig, slots]]
            old_counts.extend(
                len(ids(slots, "historical_" + k + "_ids")) for k in ("prepared", "kept")
            )
            out = dict(
                pool=pool,
                policy=policy,
                slots=len(slots),
                at_cap=len(within),
                median_full_s=np.median([r["full_s"] for r in costs]),
                median_cold_s=np.median([r["cold_with_history_s"] for r in costs]),
                historical_any=len(ids(slots, "historical_any_ids")),
                historical_kept_at_cap=len(ids(within, "historical_kept_ids")),
                internal_kept_pairs=len(ids(slots, "internal_kept_ids")),
                target_kept_pairs=len(ids(slots, "target_kept_ids")),
                kept_explore=sum(s["kept_group"] for s in slots if s["role"] == "E"),
                large_kept=sum(s["large_kept_group"] for s in slots),
                distant=sum(s["distant"] for s in slots),
                both=sum(s["both"] for s in slots),
                kept_at_cap=sum(s["kept_group"] for s in within),
                large_at_cap=sum(s["large_kept_group"] for s in within),
            )
            for label, counts in [("groups", group_counts), ("old", old_counts)]:
                for j, k in enumerate(("pool", "eligible", "selected", "prepared", "kept")):
                    out[label + "_" + k] = counts[j]
                    if j:
                        out[label + "_lost_at_" + k] = counts[j - 1] - counts[j]
                        assert counts[j - 1] >= counts[j]
            tables["funnel"].append(out)
            for target in ("local", "long"):
                final = [
                    r for r in group("accuracy") if r["stage"] == "md" and r["target"] == target
                ]
                if not final:
                    continue
                values = {k: np.mean([r[k] for r in final]) for k in accuracy.PRIMARY}
                tables["summary"].append(
                    dict(
                        pool=pool,
                        policy=policy,
                        target=target,
                        runs=len(final),
                        pass_all=sum(r["pass_all"] for r in final),
                        **values,
                    )
                )


def evaluate(out, destination):
    t, c = perf_counter(), process_time()
    if (destination / "candidates.csv").exists():
        raise FileExistsError("Refusing to overwrite an existing score archive")
    data = defaultdict(list)
    for pool in D["pools"]:
        for part in ("lock", "physical"):
            check(out / f"{pool}.{part}.json")
    for folder, tag in runs(out):
        panel(folder, tag, data)
    aggregate(data)
    for k, rs in data.items():
        table(destination / (k + ".csv"), rs)
    handoff.export(out, data["candidates"], data["selections"], data["paths"], destination)
    stamp(
        dict(
            wall_s=perf_counter() - t,
            cpu_s=process_time() - c,
            numpy=np.__version__,
            python=sys.version.split()[0],
            pyarrow=pyarrow.__version__,
        ),
        destination / "analysis.json",
    )
    print({k: len(v) for k, v in data.items()})


if __name__ == "__main__":
    root = Path(sys.argv[1])
    evaluate(root, root)
