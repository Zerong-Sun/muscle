"""Read-only check of A2 source records, B1 v1 regression and the C3/C4 receipts."""

import argparse
import csv
import hashlib
import json
import platform
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FRONT = HERE.parents[1]
ROOT = FRONT.parents[2]
RUN = HERE / "results/2026-12-29"
MD, SPLIT = RUN / "03-md", RUN / "04-resplit/splits.csv"
C3 = FRONT / "c3/v1/audit/2026-12-29"
C4 = FRONT / "c4/b1_review/results/2026-12-29/C4-B1-001"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(ok, location):
    if not ok:
        raise ValueError(f"Inconsistent handoff at {location}")


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def index(records, key="case"):
    result = {}
    for r in records:
        check(r[key] not in result, r[key])
        result[r[key]] = r
    return result


def check_sources(sources):
    paths = [
        Path(sources.__file__),
        *sources.inputs(),
        MD / "freeze.json",
        SPLIT,
        *(MD / f for f in ("states.json", "summary.csv", "events.csv", "projections.npz")),
        *(C3 / f for f in ("sources.csv", "evidence.csv", "upstream.csv")),
        *(C4 / f for f in ("meta.json", "cases.csv", "replicas.csv")),
    ]
    inputs = {str(p.relative_to(ROOT)): sha(p) for p in sorted(paths)}
    frozen = json.loads((MD / "freeze.json").read_text())
    review = json.loads((C4 / "meta.json").read_text())
    c3_files = index(rows(C3 / "sources.csv"), "file")
    check(sha(MD / "freeze.json") == review["freeze_sha256"], "B1 freeze")
    for p in paths:
        if p.parent == MD and p.name != "freeze.json":
            check(sha(p) == frozen["files"][p.name], p)
            if p.name in ("events.csv", "summary.csv"):
                check(sha(p) == c3_files[str(p.relative_to(FRONT))]["sha256"], p)
            if p.name != "events.csv":
                check(sha(p) == review["inputs"][p.name], p)
        if p.parent == C4 and p.suffix == ".csv":
            check(sha(p) == review["outputs"][p.name], p)
    for name in ("sampling/observations.npz", "internal/results/conformations.npz"):
        check(sha(FRONT / name) == frozen["inputs"][name], name)

    return inputs


def match_a2(a2, temperatures, name, b, ids):
    valid_time = 0
    for i, rid in enumerate(ids):
        r = a2.pop(rid)
        valid_time += int(r["valid_time"])
        check(
            r["continuous"]
            and r["frames"] == b["frames"]
            and r["save_interval_ps"] == b["dt"] * (1 if name == "villin" else 1000)
            and r["valid_time"] is (name == "villin")
            and not r["valid_population"],
            rid,
        )
        if name == "villin":
            check(
                r["array_key"] == "villin_refs"
                and r["offset"] == i * 20
                and [v * r["timestep_ps"] for v in r["frame_steps"]] == list(range(50, 1001, 50)),
                rid,
            )
        else:
            domain, temp = name[:-1].split("_")
            check(
                r["domain"] == domain
                and r["temperature_K"] == int(temp)
                and r["array_key"] == domain + "_bits"
                and r["frame_steps"] == list(range(400))
                and r["offset"] == (temperatures.index(int(temp)) * 5 + i) * 400,
                rid,
            )

    return valid_time


def match_c3(c3, ups, events, splits, split_hash, name, b, held):
    # C3 counts diagnostics by condition. Its table has no Villin event row.
    group = [e for e in events if e["case"] == name]
    check(all(e["record_id"] in held and e["unit"] == "ns" for e in group), name)
    left, right = (sum(e[k + "_censored"] == "True" for e in group) for k in ("left", "right"))
    passed = None
    if name != "villin":
        ev, u = c3[name], ups[name]
        check(
            ev["unit"] == b["unit"]
            and ev["reason"] == b["decision"]
            and [int(ev[k]) for k in ("records", "left", "right")] == [len(group), left, right],
            name,
        )
        trials = [s for s in splits if s["case"] == name]
        passed = sum(s["passes_all"] == "True" for s in trials)
        check(
            len(trials) == int(u["records"]) == 10
            and passed == int(u["passes_all"])
            and u["sha256"] == split_hash
            and not any(r["original"] == r["passes_all"] == "True" for r in trials)
            and u["reason"] == "posthoc_repartition"
            and ev["release_time"] == u["release_time"] == "False",
            name,
        )

    return len(group), left, right, passed


def match_c4(c4, replicas, name, b, held, data, core, summary):
    # C4 counts unbounded projections (not committors) before any B1 dwell filter.
    covered = 0
    if held:
        for rid, q in zip(held, data[name + "_q"], strict=True):
            row = replicas.pop(rid)
            counts = [
                int((q <= -core).sum()),
                int((abs(q) < core).sum()),
                int((q >= core).sum()),
            ]
            check(
                row["case"] == name
                and counts == [int(row[k]) for k in ("left", "middle", "right")]
                and sum(counts) == b["frames"]
                and bool(min(counts)) == int(row["all_three"]),
                rid,
            )
            covered += int(row["all_three"])
    receipt = c4[name]
    reasons = "|".join(b["failures"]) if name == "villin" else summary[name]["primary_failures"]
    check(receipt["reasons"] == reasons, name)
    check(
        receipt["decision"] == b["decision"]
        and receipt["c4_action"] == "withhold"
        and receipt["valid_time"] == receipt["valid_population"] == "False"
        and int(receipt["frames_per_replica"]) == b["frames"]
        and int(receipt["reviewed"]) == len(held)
        and receipt["all_three"] == ("" if name == "villin" else str(covered)),
        name,
    )

    return covered


def audit(dest):
    start, cpu = time.perf_counter(), time.process_time()
    stamp = datetime.now().astimezone().isoformat()
    if dest.exists():
        raise FileExistsError(dest)
    sys.path.insert(0, str(FRONT))
    from a2.v1 import sources

    inputs = check_sources(sources)
    # A2's on-disk source adapter, without depending on the release of records.parquet.
    a2 = index(
        (
            r
            for r in sources.records()
            if r["source"] == "sampling" or r["record_id"].startswith("internal/villin/ns_stock_")
        ),
        "record_id",
    )
    states = json.loads((MD / "states.json").read_text())
    cases = index(states["cases"])
    core = states["protocol"]["primary"]["core"]
    events, splits = rows(MD / "events.csv"), rows(SPLIT)
    summary = index(rows(MD / "summary.csv"))
    c3 = index(r for r in rows(C3 / "evidence.csv") if r["source"] == "B1")
    ups = index(r for r in rows(C3 / "upstream.csv") if r["file"] == str(SPLIT.relative_to(FRONT)))
    c4 = index(rows(C4 / "cases.csv"))
    replicas = index(rows(C4 / "replicas.csv"), "record_id")
    panel = set(cases) - {"villin"}
    check(states["role"] == "diagnostics_only" and len(panel) == 25, "B1")
    check(cases.keys() == c4.keys() and panel == summary.keys() == c3.keys() == ups.keys(), "cases")
    check({e["case"] for e in events} <= panel and {s["case"] for s in splits} == panel, "logs")

    split_hash = sha(SPLIT)
    result = []
    with np.load(MD / "projections.npz") as data:
        for name, b in cases.items():
            short = name == "villin"
            fit, held = b.get("fit", []), b.get("held_out", [])
            ids = b["record_ids"] if short else fit + held
            check(
                not any(b[f"valid_{k}"] for k in ("time", "population", "force", "structure")), name
            )
            if short:
                check(
                    b["decision"] == "insufficient_data"
                    and b["unit"] == "ps"
                    and ids == ["internal/villin/ns_stock_101", "internal/villin/ns_stock_202"],
                    name,
                )
            else:
                domain, temp = name[:-1].split("_")
                check(
                    b["decision"] == summary[name]["decision"] == "continuous_only"
                    and b["unit"] == "ns"
                    and len(fit) == 2
                    and ids == [f"sampling/{domain}/{temp}/{i}" for i in range(5)],
                    name,
                )
            clocks = match_a2(a2, sources.TEMPS, name, b, ids)
            visits, left, right, passed = match_c3(
                c3, ups, events, splits, split_hash, name, b, held
            )
            covered = match_c4(c4, replicas, name, b, held, data, core, summary)
            result.append(
                dict(
                    case=name,
                    a2_records=len(ids),
                    a2_valid_time=clocks,
                    b1_decision=b["decision"],
                    b1_valid_time=b["valid_time"],
                    events=visits,
                    left=left,
                    right=right,
                    resplit_passes=passed,
                    c3_release_time=c3.get(name, {}).get("release_time"),
                    c4_reviewed=len(held),
                    c4_all_three=covered if held else None,
                    c4_action=c4[name]["c4_action"],
                )
            )
    check(not a2 and not replicas, "unmatched records")
    dest.mkdir(parents=True, exist_ok=False)
    table = dest / "crosswalk.csv"
    with table.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=result[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)
    report = dict(
        start=stamp,
        python=platform.python_version(),
        numpy=np.__version__,
        code_sha256=sha(HERE / "handoff.py"),
        inputs=inputs,
        crosswalk_sha256=sha(table),
        a2_source="a2.v1.sources.records",
        a2_records=sum(r["a2_records"] for r in result),
        b1_cases=len(cases),
        events=len(events),
        c3_cases=len(c3),
        resplits=len(splits),
        c4_cases=len(c4),
        c4_reviewed=sum(r["c4_reviewed"] for r in result),
        c3_released=0,
        c4_all_three=sum(r["c4_all_three"] or 0 for r in result),
        scope="B1 regression only. Blank C3 receipt for Villin.",
        wall_s=time.perf_counter() - start,
        cpu_s=time.process_time() - cpu,
        gpu_hours=0,
        cost_currency=None,
    )
    (dest / "audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(len(result), "cases matched,", len(events), "diagnostic visits, no clock released")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    audit(parser.parse_args().dest)
