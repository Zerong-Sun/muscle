"""Reconcile the public 2026-12-29 C3 inputs. This audit never grants a physical clock."""

import argparse
import csv
import hashlib
import io
import json
import platform
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow
import pyarrow.csv as arrow_csv
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[2]
B1 = "b1/v1/results/2026-12-29/05-handoff"
C4 = "c4/b1_review/results/2026-12-29/C4-B1-001"
VALIDATIONS = {"dev-local": 416, "hold-base": 639, "hold-local": 883}
FILES = {
    "a2": "a2/v1/results/2026-12-29/run-01/records.parquet",
    "increment": "a2/v1/results/2026-12-29/b2-01/ingest.json",
    "release": f"{B1}/release.json",
    "conditions": f"{B1}/crosswalk.csv",
    "review": f"{C4}/cases.csv",
    "meta": f"{C4}/meta.json",
    "search": "b3/v1/results/2026-12-29/combined/handoff.csv",
    "local": "b3/v2/atomic/results/2026-12-29/scores/handoff.csv",
    **{name: f"b3/v2/results/2026-12-29/{name}/scores/validation.csv" for name in VALIDATIONS},
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def table(data, *keys):
    rows = list(csv.DictReader(io.StringIO(data.decode("utf-8"))))
    index = {tuple(row[k] for k in keys): row for row in rows}
    check(len(index) == len(rows) and all(all(k) for k in index), f"invalid keys {keys}")
    return rows


def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def fragments(data, report, out):
    """Use only metadata, with no sequences, coordinates, training labels or paths."""
    release = json.loads(data["release"])
    increment = json.loads(data["increment"])
    source = "molecular_dynamics/database/frontier/" + FILES["a2"]
    check(
        digest(data["a2"]) == release["records_sha256"] == increment["inputs"][source],
        "A2 source mismatch",
    )
    columns = (
        "record_id kind domain temperature_K split manifest_id valid_time time_scope "
        "continuous time_unit state_definition entry_state exit_state transition_time_ps"
    ).split()
    rows = pq.ParquetFile(io.BytesIO(data["a2"])).read(columns=columns).to_pylist()
    check(len({r["record_id"] for r in rows}) == len(rows) == increment["base_rows"], "A2 count")
    matched = defaultdict(list)
    output = []
    for r in rows:
        key = r["record_id"]
        check(r["split"] == "regression" and r["manifest_id"] == release["manifest_id"], key)
        check(all(r[k] is None for k in columns[-4:]), f"{key}: new event evidence")
        allowed = r["valid_time"]
        if allowed is True:
            check(
                r["continuous"] is True
                and r["time_scope"] == "within_segment"
                and r["time_unit"] == "ps",
                f"{key}: inconsistent time scope",
            )
        else:
            check(allowed is False and r["time_scope"] is None, f"{key}: missing time flag")
        case = ""
        if r["kind"] == "contacts":
            case = f"{r['domain']}_{r['temperature_K']:g}K"
        elif r["kind"] == "reference" and r["domain"] == "villin":
            case = "villin"
        if case:
            matched[case].append(allowed)
        output.append(
            dict(
                record_id=key,
                kind=r["kind"],
                b1_case=case,
                valid_time=allowed,
                time_scope=r["time_scope"],
                valid_physical_time=False,
                reason="segment_only_no_entry_exit" if allowed else "no_time_permission",
            )
        )
    total = sum(r["valid_time"] for r in output)
    extra = sum(increment["added"].values())
    check(
        increment["base_rows"] + extra == increment["rows"]
        and increment["added_valid"]["valid_time"] == 0
        and increment["total_valid"]["valid_time"] == total,
        "A2 increment requires review",
    )
    report.update(
        a2_records=len(rows),
        a2_within_segment=total,
        a2_new_records=extra,
        a2_new_valid_time=0,
        a2_merged_records=increment["rows"],
    )
    write(out / "a2.csv", output)
    return matched


def conditions(data, report, out, matched):
    release = json.loads(data["release"])
    meta = json.loads(data["meta"])
    check(meta["outputs"]["cases.csv"] == digest(data["review"]), "C4 review mismatch")
    check(meta["inputs"]["states.json"] == release["states_sha256"], "B1/C4 state mismatch")
    review = {r["case"]: r for r in table(data["review"], "case")}
    rows = table(data["conditions"], "case")
    check(
        len(rows) == release["matched_cases"] == meta["cases"]
        and {r["case"] for r in rows} == set(review) == set(matched)
        and sum(map(len, matched.values())) == release["split"]["regression"],
        "B1/C4 condition coverage",
    )
    for r in rows:
        case = r["case"]
        c = review[case]
        check(
            int(r["a2_records"]) == len(matched[case])
            and int(r["a2_valid_time"]) == sum(matched[case])
            and r["b1_decision"] == c["decision"]
            and r["c4_reviewed"] == c["reviewed"]
            and r["c4_all_three"] == c["all_three"]
            and r["c4_action"] == c["c4_action"] == "withhold"
            and r["b1_valid_time"] == c["valid_time"] == "False"
            and r["c3_release_time"] == ("" if case == "villin" else "False"),
            f"{case}: conflicting or new time evidence",
        )
        check(
            c["decision"] in ("continuous_only", "insufficient_data"),
            f"{case}: unrecognized decision",
        )
        # A blank initial-screen reason does not override the final state decision.
        reason = "|".join(filter(None, [c["decision"], c["reasons"]]))
        r.update(valid_physical_time=False, reason=reason)
    report.update(
        b1_conditions=len(rows),
        b1_records=release["split"]["regression"],
        b1_decisions=dict(Counter(r["b1_decision"] for r in rows)),
        b1_eligible=0,
        c4_withheld=len(review),
    )
    write(out / "conditions.csv", rows)


def searches(data, report, out):
    v1 = table(data["search"], "panel", "case")
    v2 = table(data["local"], "site", "state")
    check(len(v1) == 12 and len(v2) == 48, "incomplete or new B3 release")
    for r in v1:
        check(
            r["valid_time"] == "False"
            and r["reason"]
            and 0 <= int(r["confirmed"]) <= int(r["both_pass"]) <= int(r["nominated"]),
            f"B3 v1 {r['case']}: conflicting or new evidence",
        )
        r.update(valid_physical_time=False)
    for r in v2:
        check(
            r["valid_global_state"] == r["valid_time"] == "False",
            f"B3 v2 {r['site']}/{r['state']}: conflicting or new evidence",
        )
        r.update(valid_physical_time=False, reason="local_only_no_state_or_clock")
    report.update(
        b3_cases=len(v1),
        b3_nominations=sum(int(r["nominated"]) for r in v1),
        b3_eligible=0,
        b3_v2_local_rows=len(v2),
        b3_v2_status=dict(Counter(r["status"] for r in v2)),
        b3_v2_eligible=0,
    )
    write(out / "b3_v1.csv", v1)
    write(out / "b3_v2.csv", v2)


def validations(data, report, out):
    """Project only the public time authorization and count rows, not independent events."""
    rows = []
    options = arrow_csv.ConvertOptions(
        include_columns=["valid_time"], column_types={"valid_time": pyarrow.string()}
    )
    for name, expected in VALIDATIONS.items():
        flags = arrow_csv.read_csv(io.BytesIO(data[name]), convert_options=options)
        counts = Counter(flags["valid_time"].to_pylist())
        check(counts == {"False": expected}, f"B3 {name}: incomplete or new time evidence")
        rows.append(
            dict(
                batch=name,
                rows=flags.num_rows,
                valid_time_true=counts["True"],
                valid_time_false=counts["False"],
                valid_physical_time=False,
                reason="no_time_permission",
            )
        )
    report.update(
        b3_v2_validation_counts={r["batch"]: r["rows"] for r in rows},
        b3_v2_validation_rows=sum(r["rows"] for r in rows),
        b3_v2_validation_valid_time=sum(r["valid_time_true"] for r in rows),
    )
    write(out / "b3_validation.csv", rows)


def run(out, root=ROOT):
    """Write a new directory. Reject unreviewed releases and preserve failure details."""
    out.mkdir(parents=True, exist_ok=False)
    start, cpu = time.perf_counter(), time.process_time()
    report = dict(
        status="incomplete",
        valid_physical_time=False,
        source_sha256={},
        code_sha256=digest(Path(__file__).read_bytes()),
        python=platform.python_version(),
        pyarrow=pyarrow.__version__,
    )
    data = {}
    try:
        for name, rel in FILES.items():
            data[name] = (root / rel).read_bytes()
            report["source_sha256"][rel] = digest(data[name])
        matched = fragments(data, report, out)
        conditions(data, report, out, matched)
        searches(data, report, out)
        validations(data, report, out)
        report["status"] = "verified_withheld"
    except Exception as exc:
        report["error"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        report["output_sha256"] = {
            f.name: digest(f.read_bytes()) for f in sorted(out.glob("*.csv"))
        }
        summary = out / "handoff.json"
        summary.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
        write(
            out / "costs.csv",
            [
                dict(
                    op="public_handoff",
                    status=report["status"],
                    input_bytes=sum(map(len, data.values())),
                    wall_seconds=time.perf_counter() - start,
                    process_s=time.process_time() - cpu,
                    gpu_hours=0,
                )
            ],
        )
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    print(run(parser.parse_args().out)["status"])
