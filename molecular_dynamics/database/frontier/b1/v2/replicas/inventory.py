"""Review provenance and lengths. Availability of a matching row would trigger manual review."""

import argparse
import json
import time
from collections import defaultdict
from datetime import datetime
from pathlib import Path

import pyarrow
import pyarrow.parquet as pq
from followup import BASE, DOMAIN, TEMPS, f, read, validate_inputs, write

FRONT = BASE.parents[2]
BASELINE = FRONT / "a2/v1/results/2026-12-29/run-01"
INCREMENT = FRONT / "b2/v1/results/2026-12-29_B2_001/segments.parquet"
B2_LOG = BASELINE.parent / "b2-01/ingest.json"


def reason(r):
    if r["record_id"] in {f"sampling/{DOMAIN}/{int(r['temperature_K'])}/{i}" for i in range(5)}:
        f.require(
            r["force_field"] == "CHARMM22*"
            and r["solvent"] == "TIP3P"
            and r["frames"] == 400
            and r["save_interval_ps"] == 1000,
            "old record changed",
        )
        return "already_in_v1"
    if r["kind"] not in {"contacts", "reference", "segment"}:
        return "no_trajectory"
    if r["force_field"] != "CHARMM22*" or r["solvent"] != "TIP3P" or "ACEMD" not in r["protocol"]:
        return "protocol_differs"
    if r["frames"] < 400 or r["save_interval_ps"] != 1000 or not r["continuous"]:
        return "window_differs"
    raise ValueError("New potential replica; inspect lineage before evaluating")


def main(dest):
    start = datetime.now().astimezone().isoformat()
    begin, cpu = time.perf_counter(), time.process_time()
    src = validate_inputs()
    f.require(all(set(src["inventory"][str(t)]) == set("01234") for t in TEMPS), "revision")
    baseline = BASELINE / "records.parquet"
    f.require(
        read(BASELINE / "audit.json")["sha256"]["records.parquet"] == f.checksum(baseline), "A2"
    )
    relative = INCREMENT.relative_to(FRONT.parents[2]).as_posix()
    f.require(read(B2_LOG)["inputs"][relative] == f.checksum(INCREMENT), "B2")
    files = [baseline, INCREMENT]
    grouped = defaultdict(list)
    identifiers = set()
    for path in files:
        for r in pq.read_table(path, filters=[("domain", "=", DOMAIN)]).to_pylist():
            if r["temperature_K"] not in TEMPS:
                continue
            f.require(r["record_id"] not in identifiers, "duplicate row")
            identifiers.add(r["record_id"])
            grouped[
                (
                    r["source"],
                    int(r["temperature_K"]),
                    r["kind"],
                    r["force_field"],
                    r["solvent"],
                    reason(r),
                )
            ].append(r)
    rows = []
    for (source, t, kind, force, solvent, exclusion), g in sorted(grouped.items()):
        rows.append(
            dict(
                source=source,
                temp_K=t,
                kind=kind,
                force_field=force,
                solvent=solvent,
                rows=len(g),
                max_frames=max(r["frames"] for r in g),
                max_last_ps=max(
                    (r["segment_end_ps"] for r in g if r["segment_end_ps"] is not None),
                    default=None,
                ),
                exclusion=exclusion,
            )
        )
    f.require(
        sum(r["rows"] for r in rows if r["exclusion"] == "already_in_v1") == 10, "missing source"
    )
    dest.mkdir(parents=True, exist_ok=False)
    write(dest / "screen.csv", rows)
    log = dict(
        start=start,
        pyarrow=pyarrow.__version__,
        code=f.checksum(Path(__file__)),
        inputs={
            str(p.relative_to(FRONT)): f.checksum(p)
            for p in files
            + [BASELINE / "audit.json", B2_LOG, BASE / "inputs/source.json", BASE / "followup.py"]
        },
        rows=len(identifiers),
        additional_identified=0,
        screen=f.checksum(dest / "screen.csv"),
        gpu_hours=0,
        wall_s=time.perf_counter() - begin,
        cpu_s=time.process_time() - cpu,
    )
    (dest / "run.json").write_text(json.dumps(log, indent=2) + "\n")
    print(len(identifiers), "reviewed, 0 additional")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    main(cli.parse_args().output)
