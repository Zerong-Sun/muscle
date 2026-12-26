"""Reduce the pinned archives to historical IDs, ranks and distribution summaries."""

import csv
import gzip
import hashlib
import io
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "phase3"
sys.path.insert(0, str(OLD))
import replay  # noqa: E402

P = json.loads((ROOT / "protocol.json").read_text())
ARMS = P["arms"]


def require(condition, note):
    if not condition:
        raise ValueError(note)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def encode(value):
    return json.dumps(
        value, sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(",", ":")
    )


def table(records):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(records[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    return buf.getvalue()


def write_once(p, text):
    if not p.exists():
        with p.open("x", encoding="utf8") as f:
            f.write(text)
    require(p.read_text() == text, str(p))


def uniforms(task):
    return [
        (int(hashlib.sha256(f"{P['stream_key']}-{task}-{i}".encode()).hexdigest()[:12], 16) + 0.5)
        / 2**48
        for i in range(P["draws_per_arm"])
    ]


def inspect_path(cfg, cache, record, scope):
    """Summarize archive differences, restricted to the exact observed common histories."""
    initial = "".join(cfg["seq"][i] for i in cfg["positions"])
    state = list(initial)
    require(record["static"] == record["dynamic"], "diverging history")
    stats = Counter()
    highest = highest_mass = max_tv = 0.0
    raw_all = raw = effective = False
    for idx in record["order"]:
        start = cache[initial, idx]
        now = cache["".join(state), idx]
        subset = set(cfg["allowed"][idx]) if scope == "panel" else set(replay.ALPHABET[:-1])
        old = {e[2]: e for e in start["details"]}
        changed = set()
        for e in now["details"]:
            ref = old[e[2]]
            delta = max(abs(e[j] - ref[j]) for j in (3, 4))
            raw_all |= delta > P["tolerance"]
            if e[2] in subset:
                raw |= delta > P["tolerance"]
                if abs(e[5] - ref[5]) > P["tolerance"]:
                    effective = True
                    changed.add(replay.ALPHABET.index(e[2]))
        a, b = record["static_p"][idx], record["dynamic_p"][idx]
        require(max(abs(sum(v) - 1) for v in (a, b)) < 1e-5, "probability mass")
        # Single-precision archives are normalized separately before total variation.
        x, y = ([q / sum(v) for q in v] for v in (a, b))
        tv = sum(abs(u - v) for u, v in zip(x, y, strict=True)) / 2
        max_tv = max(max_tv, tv)
        highest = max(highest, max(abs(u - v) for u, v in zip(a, b, strict=True)))
        stats["top_changed"] += int(x.index(max(x)) != y.index(max(y)))
        if changed:
            highest_mass = max(highest_mass, sum(x[j] for j in changed))
            stats["changed_steps"] += 1
            stats["hit_steps"] += int(replay.ALPHABET.index(record["dynamic"][idx]) in changed)
        state[idx] = record["dynamic"][idx]
    if len(state) == 1:
        reason = "one_step"
    elif "".join(record["dynamic"][j] for j in record["order"][:-1]) == "".join(
        initial[j] for j in record["order"][:-1]
    ):
        reason = "unchanged_context"
    elif not raw:
        reason = "no_raw_delta"
    elif not effective:
        reason = "direction_unchanged"
    else:
        reason = "direction_changed"
    return dict(
        reason=reason,
        raw=int(raw),
        any_raw=int(raw_all),
        effective=int(effective),
        changed_steps=stats["changed_steps"],
        hit_steps=stats["hit_steps"],
        top_changed=stats["top_changed"],
        max_abs=highest,
        max_tv=max_tv,
        max_affected_mass=highest_mass,
    )


def prepare():
    rules, prior = replay.settings()
    require(
        prior["arms"] == ARMS and prior["output_slots_per_arm_task"] == P["draws_per_arm"], "scope"
    )
    logs = json.loads(gzip.decompress((OLD.parent / "alkali_dynamic/dynamic.json.gz").read_bytes()))
    orig = json.loads(gzip.decompress((OLD.parent / "alkali_sampling/traces.json.gz").read_bytes()))
    probs = replay.rows("alkali_dynamic/probabilities.csv")
    slots = replay.rows("phase3/slots.csv")
    tasks = {}
    decode = {}
    evidence = []
    for i, p in enumerate(rules["source_ids"], 1):
        h = f"H{i:02d}"
        cfg = json.loads(orig[p + ".json"])
        start = "".join(cfg["seq"][j] for j in cfg["positions"])
        cache = {(r["background"], r["site"]): r for r in logs[p + "_rows.json"]}
        labels = {}
        for block in P["observed"]:
            task = h + "-" + block
            track = [r for r in slots if r["task"] == task]
            data = replay.archive_rows(p, block, orig, logs, cfg, P["draws_per_arm"])
            for sr, r in zip(track, data, strict=True):
                require(int(sr["seed"]) == r["seed"] and int(sr["rep"]) == r["index"], "unaligned")
                for arm, name in zip(ARMS[:3], ("standard", "static", "dynamic"), strict=True):
                    require(labels.setdefault(r[name], sr[arm]) == sr[arm], "inconsistent ID")
                diagnostic = inspect_path(cfg, cache, r, block)
                require(
                    diagnostic["raw"] == int(sr["raw_delta_flag"])
                    and diagnostic["effective"] == int(sr["direction_delta_flag"]),
                    "funnel",
                )
                evidence.append(dict(task=task, slot=sr["slot"], **diagnostic))
            tasks[task] = dict(
                source="observed", pools={a: [v[a] for v in track] for a in ARMS[:3]}
            )
        for block in P["distribution_check"]:
            data = [r for r in probs if r["protein"] == p and r["mode"] == block]
            require(
                len(data) == len(set(r["code"] for r in data)) == len(cfg["labels"]),
                "incomplete archive",
            )
            for item in data:
                labels.setdefault(item["code"], h + "I" + str(len(labels) + 1).zfill(2))
            tasks[h + "-" + block] = dict(
                source="distribution",
                uniforms=uniforms(h),
                ids=[labels[r["code"]] for r in data],
                masses={
                    a: [float(r[col]) for r in data]
                    for a, col in zip(ARMS[:3], ["standard", "static", "dynamic"], strict=True)
                },
            )
        require(len(labels) == len(set(labels.values())), "ID collision")
        decode.update({key: (p, c) for c, key in labels.items()})
        for block in P["blocks"]:
            package = tasks[h + "-" + block]
            use = set(
                package["ids"] if block in P["distribution_check"] else package["pools"]["original"]
            )
            metrics = {}
            for code, identifier in labels.items():
                if identifier not in use:
                    continue
                if block == "heldout":
                    fixed = logs[p + "_heldout.json"][start]
                    metrics[identifier] = round(
                        sum(
                            row[opts.index(a)]
                            for a, opts, row in zip(code, cfg["allowed"], fixed, strict=True)
                        ),
                        10,
                    )
                else:
                    metrics[identifier] = replay.scores(cfg, code)
            # Remove score scales and biological identifiers. Preserve ties and order.
            unique = sorted(set(metrics.values()))
            package["ordinal"] = {key: unique.index(value) for key, value in metrics.items()}
    return tasks, evidence, decode


if __name__ == "__main__":
    packets, diagnostics, _ = prepare()
    write_once(ROOT / "anonymous.json", encode(packets) + "\n")
    write_once(ROOT / "path_audit.csv", table(diagnostics))
    print("packets", len(packets), "diagnostics", len(diagnostics))
