"""Verify locally pinned inputs and individual receipts, then join existing measurements."""

import json
import sys
from collections import Counter, defaultdict
from datetime import datetime
from statistics import mean, median

from execute import canonical, check_lock, current_files, jobs, sum256
from worker import read_packet, score

from archive import ARMS, ROOT, P, digest, encode, prepare, replay, require, table, write_once

SEAL = "877eac3e9062f46b6e323d2974b7f453fc5f7f9b57a08cdff23135889dbe3dd6"


def verify_record(line, task, arm, packet, *, retain_overrun=False):
    require(
        isinstance(line, dict)
        and set(line)
        == {
            "order",
            "input_sha256",
            "receipt",
            "cpu_ns",
            "wall_ns",
            "end_to_end_wall_ns",
            "overrun",
            "time_utc",
        },
        "receipt schema",
    )
    require(type(line["order"]) is int and isinstance(line["receipt"], str), "receipt types")
    require(
        all(
            type(line[k]) is int and line[k] > 0
            for k in ("cpu_ns", "wall_ns", "end_to_end_wall_ns")
        ),
        "invalid timing",
    )
    over = line["cpu_ns"] > P["cpu_ns_cap"]
    require(line["overrun"] is over and (retain_overrun or not over), "over budget")
    r = read_packet(line["receipt"])
    expected = score(dict(task=task, arm=arm, input=packet))
    require(canonical(expected) == canonical(r), "wrong decision or extra fields")
    require((r["task"], r["arm"]) == (task, arm), "run order")
    require(
        sum256(canonical(dict(task=task, arm=arm, input=packet))) == line["input_sha256"],
        "input drift",
    )
    require(0 < line["wall_ns"] <= line["end_to_end_wall_ns"], "clock")
    source = "original" if arm == "joint" else arm
    seq = r["pool"]
    require(len(seq) == P["draws_per_arm"], "slots")
    if packet["source"] == "observed":
        require(seq == packet["pools"][source], "observation mismatch")
    else:
        probs = packet["masses"][source]
        require(abs(sum(probs) - 1) < 1e-9 and min(probs) >= 0, "invalid distribution")
        for x, c in zip(packet["uniforms"], seq, strict=True):
            index = packet["ids"].index(c)
            require(
                sum(probs[:index]) / sum(probs) <= x < sum(probs[: index + 1]) / sum(probs),
                "unpaired draw",
            )
    signal = packet["ordinal"] if arm == "joint" else None
    require(r["pick"] == replay.choose(seq, signal), "independent check")
    require(r["unique"] == len(set(seq)), "unique")
    ranking = sorted(Counter(seq).values(), reverse=True) + [0]
    require(r["top_gap"] == ranking[0] - ranking[1], "margin")
    if signal is not None:
        count = Counter(seq)

        def rank(k, field):
            return sum((field[j] > field[k]) + 0.5 * (field[j] == field[k]) for j in count)

        totals = [rank(k, count) + rank(k, signal) for k in count]
        require(r["rank_tie"] == (totals.count(min(totals)) > 1), "tie flag")
        require(
            r["conflict"] == (signal[replay.choose(seq)] < max(signal[k] for k in count)),
            "conflict flag",
        )
    return r


def receipts(packets):
    require(
        digest(ROOT / "sealed.json")
        == "828c01d94cf9cfe0a697f9b3ba8caaa62e2144d5c477361444fe1fbc756f571f",
        "historical seal changed",
    )
    stamp = read_packet((ROOT / "sealed.json").read_bytes())
    require(check_lock() == stamp["before_sha256"], "changed lock")
    path = ROOT / "receipts.jsonl"
    require(digest(path) == stamp["receipts_sha256"] == SEAL, "changed receipts")
    previous = datetime.fromisoformat(json.loads((ROOT / "before.json").read_text())["time_utc"])
    raw = path.read_text().splitlines()
    require(len(raw) == len(packets) * len(ARMS), "incomplete execution")
    grouped = defaultdict(dict)
    for n, line in enumerate(raw):
        i, j = divmod(n, 4)
        task = sorted(packets)[i]
        arm = ARMS[(i + j) % 4]
        data = json.loads(line)
        ts = datetime.fromisoformat(data["time_utc"])
        require(
            previous <= ts <= datetime.fromisoformat(stamp["closed_utc"]) and data["order"] == i,
            "timestamp",
        )
        previous = ts
        entry = verify_record(data, task, arm, packets[task])
        grouped[task][arm] = {
            **entry,
            **{k: data[k] for k in ("cpu_ns", "wall_ns", "end_to_end_wall_ns")},
        }
    return grouped


def check_repeat(directory, *, unsealed=False):
    start = read_packet((directory / "start.json").read_bytes())
    require(
        start["files"] == current_files()
        and start["before_sha256"] == check_lock()
        and start["purpose"] == "regression_only",
        "wrong run input",
    )
    packets = read_packet((ROOT / "anonymous.json").read_bytes())
    archived = receipts(packets)
    log = directory / "receipts.jsonl"
    lines = log.read_bytes().splitlines()
    previous = datetime.fromisoformat(start["started_utc"])
    failed = set()
    for row, (i, task, arm, _) in zip(lines, jobs(packets), strict=True):
        line = read_packet(row)
        result = verify_record(line, task, arm, packets[task], retain_overrun=True)
        require(line["order"] == i, "run order")
        stamp = datetime.fromisoformat(line["time_utc"])
        require(previous <= stamp, "time moved backwards")
        previous = stamp
        require(all(archived[task][arm][k] == v for k, v in result.items()), "decision drift")
        if line["overrun"]:
            failed.add(task)
    summary = dict(
        start_sha256=digest(directory / "start.json"),
        receipts_sha256=digest(log),
        matched=len(lines),
        within_budget=len(packets) - len(failed),
        excluded_tasks=sorted(failed),
        full_budget_confirmed=False,
        release=False,
    )
    if not unsealed:
        require(
            read_packet((directory / "complete.json").read_bytes()) == summary, "bad completion"
        )
    return summary


def lookup(decode):
    mapping = {v: k for k, v in decode.items()}
    values = defaultdict(dict)
    batches = defaultdict(set)
    for r in replay.rows("alkali_sampling/measurements.csv"):
        k = (r["protein"], r["code"])
        require(k in mapping, "missing alias")
        label = mapping[k]
        batch = r["batch"]
        require(batch not in values[label], "duplicate cell")
        v = tuple(float(r[f]) for f in ("low", "mid", "high"))
        require(0 <= v[0] <= v[1] <= v[2], "invalid interval")
        values[label][batch] = v
        batches[label[:3]].add(batch)
    for label, v in values.items():
        require(set(v) == batches[label[:3]], "partial record")
    return dict(values), batches


def difference(base, item, values):
    if base not in values or item not in values:
        return ("missing", "", "", "")
    if base == item:
        return ("shared", 0, 0, 0)
    x, y = values[base], values[item]
    require(set(x) == set(y), "unmatched protocols")
    lo, mid, hi = (round(mean(y[k][i] - x[k][2 - i] for k in x), 6) for i in range(3))
    return ("lower" if hi < 0 else "higher" if lo > 0 else "overlap", lo, mid, hi)


def build():
    packets, evidence, decode = prepare()
    require(
        encode(packets) + "\n" == (ROOT / "anonymous.json").read_text(), "unexpected input data"
    )
    require(table(evidence) == (ROOT / "path_audit.csv").read_text(), "path audit drift")
    by_task = receipts(packets)
    values, batches = lookup(decode)
    baseline = {(r["task"], r["arm"]): r["replay_id"] for r in replay.rows("phase3/choices.csv")}
    outcomes = []
    budgets = []
    diagnoses = []
    costs = []
    for task, r in sorted(by_task.items()):
        packet = packets[task]
        orig = r["original"]
        dyn = r["dynamic"]
        joint = r["joint"]
        require(orig["pool"] == joint["pool"], "joint uses fresh pool")
        costs.append(
            dict(
                task=task,
                **{a + "_cpu_ns": r[a]["cpu_ns"] for a in ARMS},
                **{a + "_within_original": int(r[a]["cpu_ns"] <= orig["cpu_ns"]) for a in ARMS[1:]},
                all_within_original=int(max(r[a]["cpu_ns"] for a in ARMS) <= orig["cpu_ns"]),
                equal_units=int(all(len(b["pool"]) == 32 for b in r.values())),
                common_cap_pass=int(all(b["cpu_ns"] <= P["cpu_ns_cap"] for b in r.values())),
                full_cost_verified=0,
            )
        )
        source = task[:3]
        for arm, b in r.items():
            if packet["source"] == "observed":
                require(baseline.pop((task, arm)) == b["pick"], "historical match")
            budgets.append(
                dict(
                    task=task,
                    arm=arm,
                    slots=len(b["pool"]),
                    seats=1,
                    retries=0,
                    cpu_cap_ns=P["cpu_ns_cap"],
                    cpu_ns=b["cpu_ns"],
                    wall_ns=b["wall_ns"],
                    total_wall_ns=b["end_to_end_wall_ns"],
                    unique=b["unique"],
                    pick=b["pick"],
                    required=len(batches[source]),
                    observed=len(values.get(b["pick"], {})),
                )
            )
        for left, right in [
            ("dynamic", "original"),
            ("dynamic", "static"),
            ("static", "original"),
            ("joint", "original"),
        ]:
            a, b = r[left], r[right]
            status, lo, mid, hi = difference(b["pick"], a["pick"], values)
            outcomes.append(
                dict(
                    task=task,
                    contrast=left + "-" + right,
                    changed_slots=sum(x != y for x, y in zip(a["pool"], b["pool"], strict=True)),
                    changed_set=int(set(a["pool"]) != set(b["pool"])),
                    changed_pick=int(a["pick"] != b["pick"]),
                    status=status,
                    low_pp=lo,
                    mid_pp=mid,
                    high_pp=hi,
                )
            )
        changed = sum(x != y for x, y in zip(orig["pool"], dyn["pool"], strict=True))
        if orig["unique"] == 1:
            reason = "single_id"
        elif not joint["conflict"]:
            reason = "agreement"
        elif joint["rank_tie"] and joint["pick"] == orig["pick"]:
            reason = "tie_retained"
        else:
            reason = "different_pick" if joint["pick"] != orig["pick"] else "other"
        mass_gap = ""
        if packet["source"] == "distribution":
            mass_gap = max(
                abs(u - v)
                for u, v in zip(
                    packet["masses"]["static"], packet["masses"]["dynamic"], strict=True
                )
            )
        diagnoses.append(
            dict(
                task=task,
                distinct=orig["unique"],
                joint_reason=reason,
                original_lead=orig["top_gap"],
                dynamic_lead=dyn["top_gap"],
                changed_slots=changed,
                lead_exceeds_twice_changes=int(orig["top_gap"] > 2 * changed),
                dynamic_pick_changed=int(orig["pick"] != dyn["pick"]),
                joint_pick_changed=int(orig["pick"] != joint["pick"]),
                max_static_dynamic_mass_gap=mass_gap,
            )
        )
    require(not baseline, "unverified choices")
    summary = dict(
        prospective=False,
        release=False,
        full_budget_confirmed=False,
        score_path=Counter(r["reason"] for r in evidence),
        changed_steps=sum(r["changed_steps"] for r in evidence),
        changed_option_selected=sum(r["hit_steps"] for r in evidence),
        leading_option_changes=sum(r["top_changed"] for r in evidence),
        max_affected_mass=max(r["max_affected_mass"] for r in evidence),
        max_tv=max(r["max_tv"] for r in evidence),
        blocks={},
        costs={},
    )
    for block in P["blocks"]:
        d = [r for r in diagnoses if r["task"].endswith("-" + block)]
        rows = [
            r
            for r in outcomes
            if r["task"].endswith("-" + block) and r["contrast"] == "dynamic-original"
        ]
        summary["blocks"][block] = dict(
            joint=Counter(r["joint_reason"] for r in d),
            changed_slots=sum(r["changed_slots"] for r in rows),
            changed_sets=sum(r["changed_set"] for r in rows),
            robust_lead=sum(r["lead_exceeds_twice_changes"] for r in d),
            changed_pick=sum(r["changed_pick"] for r in rows),
            coverage=Counter(r["status"] for r in rows),
        )
    for arm in ARMS:
        jobs = [r for r in budgets if r["arm"] == arm]
        cpu = [r["cpu_ns"] for r in jobs]
        summary["costs"][arm] = dict(
            runs=len(cpu),
            cpu_total_ns=sum(cpu),
            cpu_median_ns=median(cpu),
            cpu_peak_ns=max(cpu),
            total_wall_ns=sum(r["total_wall_ns"] for r in jobs),
            cells=sum(r["required"] for r in jobs),
            matched=sum(r["observed"] for r in jobs),
        )
    return {
        "budget_check.csv": table(costs),
        "accounting.csv": table(budgets),
        "effects.csv": table(outcomes),
        "diagnosis.csv": table(diagnoses),
        "summary.json": json.dumps(summary, indent=2, sort_keys=True) + "\n",
    }


if __name__ == "__main__":
    if "--repeat" in sys.argv:
        from pathlib import Path

        print(json.dumps(check_repeat(Path(sys.argv[sys.argv.index("--repeat") + 1])), indent=2))
    for filename, data in build().items():
        if "--write" in sys.argv:
            write_once(ROOT / filename, data)
        require((ROOT / filename).read_text() == data, filename)
        print(filename, "verified")
