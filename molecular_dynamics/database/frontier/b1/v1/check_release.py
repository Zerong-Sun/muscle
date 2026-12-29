"""Optional second cross-check against the actual local A2 parquet release."""

import json
import time
from collections import Counter
from datetime import datetime
from pathlib import Path

import pyarrow.parquet as pq
from handoff import FRONT, MD, ROOT, check, index, match_a2, sha

SOURCE = FRONT / "a2/v1/results/2026-12-29/run-01"


def validate():
    begin, cpu = time.perf_counter(), time.process_time()
    stamp = datetime.now().astimezone().isoformat()
    audit = json.loads((SOURCE / "audit.json").read_text())
    parquet = SOURCE / "records.parquet"
    checksum = sha(parquet)
    check(checksum == audit["sha256"]["records.parquet"], "A2 parquet hash")
    cases = json.loads((MD / "states.json").read_text())["cases"]
    rows = index(
        (
            r
            for r in pq.read_table(parquet).to_pylist()
            if r["source"] == "sampling" or r["record_id"].startswith("internal/villin/ns_stock_")
        ),
        "record_id",
    )
    split = Counter(r["split"] for r in rows.values())
    check(len(rows) == 127 and split == {"regression": 127}, "A2 split")
    candidates = [FRONT / "sampling/observations.npz", FRONT / "internal/results/conformations.npz"]
    inputs = {str(p.relative_to(ROOT)): sha(p) for p in candidates}
    for rid, r in rows.items():
        check(
            r["manifest_id"] == audit["manifest_id"]
            and r["source_sha256"] == inputs[r["data_path"]]
            and not r["valid_force"],
            rid,
        )
    for case in cases:
        ids = case["record_ids"] if case["case"] == "villin" else case["fit"] + case["held_out"]
        match_a2(rows, [320, 348, 379, 413, 450], case["case"], case, ids)
    check(not rows, "unmatched A2 records")
    return dict(
        start=stamp,
        code_sha256=sha(Path(__file__)),
        manifest_id=audit["manifest_id"],
        records_sha256=checksum,
        states_sha256=sha(MD / "states.json"),
        source_hashes=inputs,
        split=split,
        matched_cases=len(cases),
        wall_s=time.perf_counter() - begin,
        cpu_s=time.process_time() - cpu,
        gpu_hours=0,
    )


if __name__ == "__main__":
    print(json.dumps(validate(), indent=2))
