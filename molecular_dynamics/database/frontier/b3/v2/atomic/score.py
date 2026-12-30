"""Post-freeze readback. A trajectory not observed is not evidence of absence."""

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from evidence import START, guard, parse, read
from search_atomic import ARMS, Model, angles, delta, fmt, save_csv, sha

HERE = Path(__file__).resolve().parent
SEAL = "f9856467c21434095c7b1e663c765546a6607f64be8ac2af611f296638f60d47"


def interval(k, n):
    z = 1.95996398454
    center = k + z * z / 2
    w = z * math.sqrt(k * (1 - k / n) + z * z / 4)
    return max(0.0, (center - w) / (n + z * z)), min(1.0, (center + w) / (n + z * z))


def key(q):
    return int(q["site"]), int(q["state"])


def check_files(root, receipt):
    if sha(root / "freeze.json") != receipt:
        raise ValueError("wrong receipt")
    record = json.loads((root / "freeze.json").read_text())
    assert record["costs"] == sha(root / "costs.csv")
    rows = read(root / "costs.csv")
    for q in rows:
        assert sha(root / q["filename"]) == q["sha256"]
    return rows


def runs(mask, length):
    return (
        np.flatnonzero(np.convolve(mask.astype(int), np.ones(length, int), "valid") == length)
        + length
        - 1
    )


def revisit(m, f):
    # All seven constituent four-frame windows in each 10-frame run must be valid.
    valid = np.array([m.describe(f[j : j + 4])[0] for j in range(len(f) - 3)])
    good = set(runs(valid, 7) + 3)
    ang = angles(f, m.idx)
    arrivals = {}
    for k, s in enumerate(m.sites):
        home = runs(np.abs(delta(ang[:, k], m.initial[k])) <= 40, 10)
        for u in (-60, 60, 180):
            if m.initial[k] == u:
                continue
            far = (np.abs(delta(ang[:, k], u)) <= 40) & (np.abs(delta(ang[:, k], m.base[k])) >= 60)
            hit = sorted(set(runs(far, 10)) & good)
            if not hit:
                continue
            back = [int(t) for t in home if t >= hit[0] + 10 and t in good]
            again = [int(t) for t in hit if back and t >= back[0] + 10]
            arrivals[int(s), u] = tuple(
                round((v[0] + 1) / 10, 1) if v else "" for v in (hit, back, again)
            )
    return arrivals


def score(root, out, receipt, extra, returns):
    clock = time.monotonic()
    c0 = time.process_time()
    pred = root / "predictions"
    src = root / "production"
    guard(src, pred, receipt)
    more = check_files(root / "extended", extra)
    unbiased = check_files(root / "returns", returns)
    assert json.loads((root / "extended/freeze.json").read_text())["receipt"] == receipt
    returned = json.loads((root / "returns/freeze.json").read_text())
    assert returned["model"] == sha(HERE / "search_atomic.py") and returned["plan"] == sha(
        HERE / "RETURN.md"
    )
    ref = HERE / "reference"
    if sha(ref / "seal.sha256") != SEAL:
        raise ValueError("wrong reference")
    for line in (ref / "seal.sha256").read_text().splitlines():
        digest, p = line.split(maxsplit=1)
        if sha(ref / p) != digest:
            raise ValueError(p)
    gold = {key(r) for r in read(ref / "sealed/targets.csv")}
    nom = read(pred / "nominations.csv")
    trials = read(pred / "trials.csv")
    costs = read(src / "costs.csv")
    seen = set().union(*(parse(q["submitted"]) for q in trials))
    m = Model(START, 8720812)
    all_keys = {
        (int(s), int(t))
        for s, b in zip(m.sites, m.initial, strict=True)
        for t in (-60, 60, 180)
        if b != t
    }
    assert gold <= all_keys and seen <= all_keys
    events = []
    for r in unbiased:
        with np.load(root / "returns" / r["filename"]) as z:
            f = z["frames"].astype(float)
        assert len(f) == 300 and r["steps"] == "15000"
        hits = revisit(m, f)
        for s, t in sorted(all_keys):
            first, back, again = hits.get((s, t), ("", "", ""))
            events.append(
                dict(
                    replica=r["replica"],
                    site=s,
                    state=t,
                    submitted=int((s, t) in seen),
                    target=int((s, t) in gold),
                    arrival_ps=first,
                    home_ps=back,
                    rearrival_ps=again,
                    censored=int(not first),
                    exposure_ps=30,
                )
            )
    inventory = []
    targets = []
    discs = []
    budgets = []
    summary = []
    for k in sorted(all_keys):
        supports = [r for r in nom if key(r) == k and int(r["submitted"])]
        coverage = [r for r in events if key(r) == k]
        extra_rows = [r for r in more if key(r) == k]
        status = (
            ("supported" if k in gold else "unknown")
            if supports
            else ("missed" if k in gold else "unsubmitted")
        )
        inventory.append(
            dict(
                site=k[0],
                state=k[1],
                status=status,
                methods=" ".join(sorted({q["arm"] for q in supports})),
                seed_count=len({q["seed"] for q in supports}),
                trials=" ".join(q["trial"] for q in supports),
                extra_n=len(extra_rows),
                extra_tail4=sum(int(r["tail4"]) for r in extra_rows) if extra_rows else "",
                arrivals=sum(bool(r["arrival_ps"]) for r in coverage),
                revisits=sum(bool(r["rearrival_ps"]) for r in coverage),
                valid_global_state=False,
                valid_population=False,
                valid_time=False,
                valid_force=False,
            )
        )
    for q in trials:
        trial = q["trial"]
        prefix = dict(trial=trial, arm=q["arm"], seed=q["seed"])
        rounds = [r for r in costs if r["trial"] == trial]
        assert [int(r["steps"]) for r in rounds] == [3000, 6000, 9000]
        proposals = [p for p in nom if p["trial"] == trial and int(p["submitted"])]
        assert {key(p) for p in proposals} == parse(q["submitted"])
        by_key = {
            k: min(int(r["confirmed_round"]) for r in proposals if key(r) == k)
            for k in parse(q["submitted"])
        }
        hits = set(by_key) & gold
        for k in sorted(gold):
            first = rounds[by_key[k] - 1] if k in by_key else {}
            targets.append(
                dict(
                    **prefix,
                    site=k[0],
                    state=k[1],
                    confirmed=int(bool(first)),
                    censored=int(not first),
                    first_steps=first.get("steps"),
                    first_cpu_s=first.get("cpu_s"),
                    first_wall_s=first.get("wall_s"),
                    exposure_steps=9000,
                    exposure_cpu_s=rounds[-1]["cpu_s"],
                )
            )
        first = rounds[min(by_key[k] for k in hits) - 1] if hits else {}
        discs.append(
            dict(
                **q,
                matched=fmt(hits),
                unknown=fmt(set(by_key) - gold),
                target_n=len(gold),
                hits=len(hits),
                recall=len(hits) / len(gold),
                spontaneous_matches=fmt(parse(q["two_A"]) & gold),
                first_steps=first.get("steps"),
                first_cpu_s=first.get("cpu_s"),
                first_wall_s=first.get("wall_s"),
                censored=int(not first),
                exposure_steps=9000,
                cpu_s=rounds[-1]["cpu_s"],
                wall_s=rounds[-1]["wall_s"],
            )
        )
        for field, limits in [("steps", [3000, 6000, 9000]), ("cpu_s", [20, 40, 60, 80, 100, 120])]:
            for b in limits:
                cutoff = sum(float(r[field]) <= b for r in rounds)
                ready = {k for k, v in by_key.items() if v <= cutoff}
                budgets.append(
                    dict(
                        **prefix,
                        unit=field,
                        limit=b,
                        rounds=cutoff,
                        submitted=len(ready),
                        confirmed=len(ready & gold),
                        unknown=len(ready - gold),
                        recall=len(ready & gold) / len(gold),
                    )
                )
    target_rates = []
    for arm in ARMS:
        rows = [r for r in discs if r["arm"] == arm]
        n = len(rows)
        s = sum(r["hits"] > 0 for r in rows)
        lo, hi = interval(s, n)
        union = set().union(*(parse(r["matched"]) for r in rows))
        summary.append(
            dict(
                arm=arm,
                successful_trials=s,
                seeds=n,
                any_low95=lo,
                any_high95=hi,
                target_n=len(gold),
                unique_hits=len(union),
                matches=fmt(union),
                mean_recall=np.mean([r["recall"] for r in rows]),
                unique_unknown=len(set().union(*(parse(r["unknown"]) for r in rows))),
                submitted=sum(len(parse(r["submitted"])) for r in rows),
                matched=sum(r["hits"] for r in rows),
                nominated=sum(int(r["nominated"]) for r in rows),
                both=sum(int(r["both"]) for r in rows),
                cpu_s=sum(float(r["cpu_s"]) for r in rows),
                median_cpu_s=np.median([float(r["cpu_s"]) for r in rows]),
            )
        )
        for k in sorted(gold):
            count = sum(k in parse(r["matched"]) for r in rows)
            lo, hi = interval(count, n)
            target_rates.append(
                dict(
                    arm=arm,
                    site=k[0],
                    state=k[1],
                    hits=count,
                    seeds=n,
                    rate=count / n,
                    low95=lo,
                    high95=hi,
                )
            )
    out.mkdir()
    for name, rows in [
        ("summary", summary),
        ("discoveries", discs),
        ("targets", targets),
        ("budget", budgets),
        ("rates", target_rates),
        ("handoff", inventory),
        ("visits", events),
    ]:
        save_csv(out / f"{name}.csv", rows)
    record = dict(
        code=sha(__file__),
        prediction=receipt,
        extra=extra,
        returns=returns,
        seal=SEAL,
        wall_s=time.monotonic() - clock,
        cpu_s=time.process_time() - c0,
        tables={p.name: sha(p) for p in sorted(out.glob("*.csv"))},
    )
    (out / "audit.json").write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    score(Path(sys.argv[1]), Path(sys.argv[2]), *sys.argv[3:])
