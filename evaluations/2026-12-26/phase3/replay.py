"""Audit a closed, published historical sample. No new inputs, models or sequences."""

import csv
import gzip
import hashlib
import io
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
RULE_DIGEST = "974e37f381e65dae53fdfa8b872c6fbcdf514f128a9225819fbecdc63153952d"
ARMS = ("original", "static", "dynamic", "joint")
ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"


def check(valid, message):
    if not valid:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def settings():
    path = HERE / "rules.json"
    check(sha(path) == RULE_DIGEST, "rule drift")
    rules = json.loads(path.read_text())
    for name, digest in rules["sha256"].items():
        check(sha(BASE / name) == digest, name)
    protocol = json.loads((BASE / "phase2/protocol.json").read_text())
    check(tuple(protocol["arms"]) == ARMS and protocol["selection_slots_per_arm_task"] == 1, "arms")
    return rules, protocol


def rows(name):
    with (BASE / name).open(newline="") as f:
        return list(csv.DictReader(f))


def dump(data):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
    return buf.getvalue()


def save(name, text, write):
    p = HERE / name
    if write and not p.exists():
        p.write_text(text)
    check(p.read_text() == text, name)


def choose(pool, signal=None):
    # Anonymous historical IDs only. A joint replay shares the original sample.
    counts = Counter(pool)
    if signal is None:
        return max(counts, key=counts.get)

    def midrank(x, values):
        return (
            1
            + sum(values[y] > values[x] for y in counts)
            + sum(values[y] == values[x] and x != y for y in counts) / 2
        )

    return min(counts, key=lambda k: (midrank(k, counts) + midrank(k, signal), -counts[k]))


def prob_diff(a, b):
    return max(abs(x - y) for u, v in zip(a, b, strict=True) for x, y in zip(u, v, strict=True))


def archive_rows(p, scope, old, logs, config, limit):
    tag = f"{p}_{scope}"
    ctl = logs[tag + "_control.json"]
    dyn = logs[tag + "_dynamic.json"]
    previous = [json.loads(line) for line in old[tag + "_0.1_matrix.jsonl"].splitlines()]
    check(len(ctl) == limit and len(set((r["seed"], r["index"]) for r in ctl)) == limit, tag)
    columns = [[ALPHABET.index(k) for k in subset] for subset in config["allowed"]]
    for a, b, c in zip(ctl, dyn, previous, strict=True):
        check(all(a[k] == b[k] == c[k] for k in ("seed", "index", "order")), tag)
        check(a["standard"] == c["standard"] and a["static"] == c["matrix"], tag)
        for new, prior in [("standard_p", "p"), ("static_p", "q")]:
            check(
                [[u[i] for i in ids] for u, ids in zip(a[new], columns, strict=True)] == c[prior],
                tag,
            )
        yield {**a, **b}


def scores(config, code):
    # Read the already recorded scalar direction for each observed output component.
    recorded = {(i - 1, key): val for i, _, key, _, _, val, _ in config["details"]}
    terms = [
        0 if config["seq"][i] == letter else recorded[i, letter]
        for i, letter in zip(config["positions"], code, strict=True)
    ]
    return round(sum(terms), 10)


def label_changes(config, cache, r, tol, scope):
    # Distinguish a raw score change from a change to the stored decision direction.
    state = [config["seq"][i] for i in config["positions"]]
    start = "".join(state)
    raw = direction = all_direction = 0
    for index in r["order"]:
        block = cache["".join(state), index]
        ref = cache[start, index]
        base = {(k[0], k[2]): k[3:6] for k in ref["details"]}
        for entry in block["details"]:
            m, e, s = base[entry[0], entry[2]]
            all_direction = max(all_direction, abs(s - entry[5]))
            if scope == "panel" and entry[2] not in config["allowed"][index]:
                continue
            raw = max(raw, abs(m - entry[3]), abs(e - entry[4]))
            direction = max(direction, abs(s - entry[5]))
        state[index] = r["dynamic"][index]
    return int(raw > tol), int(direction > tol), int(all_direction > tol)


def replay():
    rules, protocol = settings()
    logs = json.loads(gzip.decompress((BASE / "alkali_dynamic/dynamic.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((BASE / "alkali_sampling/traces.json.gz").read_bytes()))
    tasks = []
    slot_table = []
    picks = []
    sensitivity = []
    ids = {}
    for no, p in enumerate(rules["source_ids"], 1):
        config = json.loads(old[p + ".json"])
        cache = {(a["background"], a["site"]): a for a in logs[p + "_rows.json"]}
        ids[p] = {}
        for scope in rules["scopes"]:
            task = f"H{no:02d}-{scope}"
            data = list(
                archive_rows(p, scope, old, logs, config, protocol["output_slots_per_arm_task"])
            )
            check(sorted(Counter(r["seed"] for r in data).values()) == [8] * 4, task)
            pool = {a: [] for a in ARMS}
            env = {}
            slots = []
            for i, r in enumerate(data):
                for arm, name in zip(
                    ARMS, ["standard", "static", "dynamic", "standard"], strict=True
                ):
                    code = r[name]
                    label = ids[p].setdefault(code, f"H{no:02d}I{len(ids[p]) + 1:02d}")
                    pool[arm].append(label)
                    if arm == "joint":
                        env[label] = scores(config, code)
                raw, direction, full = label_changes(
                    config, cache, r, rules["numerical_tolerance"], scope
                )
                rec = dict(
                    task=task,
                    slot=i + 1,
                    seed=r["seed"],
                    rep=r["index"],
                    order="-".join(map(str, r["order"])),
                    **{a: pool[a][-1] for a in ARMS},
                    raw_delta_flag=raw,
                    direction_delta_flag=direction,
                    unmasked_direction_flag=full,
                    dynamic_static_max_abs=prob_diff(r["dynamic_p"], r["static_p"]),
                    dynamic_original_max_abs=prob_diff(r["dynamic_p"], r["standard_p"]),
                )
                slots.append(rec)
                slot_table.append(rec)
            selected = {}
            for arm, seq in pool.items():
                signal = env if arm == "joint" else None
                selected[arm] = choose(seq, signal)
                same = 0
                for seed in sorted({r["seed"] for r in slots}):
                    partial = [r[arm] for r in slots if r["seed"] != seed]
                    pick = choose(partial, signal)
                    same += pick == selected[arm]
                    sensitivity.append(
                        dict(
                            task=task,
                            arm=arm,
                            omit_seed=seed,
                            replay_id=pick,
                            same=int(pick == selected[arm]),
                        )
                    )
                picks.append(
                    dict(
                        task=task,
                        source=p,
                        scope=scope,
                        arm=arm,
                        origin="original_pool_reused" if arm == "joint" else "archived_draws",
                        slots=len(seq),
                        unique=len(set(seq)),
                        duplicates=len(seq) - len(set(seq)),
                        replay_id=selected[arm],
                        unchanged_omit_seed=same,
                        actual_pick="unrecorded",
                        compute_cost="unverified",
                        confirmatory=0,
                    )
                )
            tasks.append((task, p, scope, slots, selected))
    return (
        tasks,
        ids,
        {
            "slots.csv": dump(slot_table),
            "choices.csv": dump(picks),
            "omit_seed.csv": dump(sensitivity),
        },
    )


if __name__ == "__main__":
    _, _, outputs = replay()
    for key, text in outputs.items():
        save(key, text, "--write" in sys.argv)
        print(key, sha(HERE / key))
