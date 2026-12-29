"""Observed reference-to-reference spread by domain, not a population interval."""

import argparse
import csv
import io
import math
from collections import defaultdict
from pathlib import Path

RUN = Path(__file__).resolve().parents[1] / "results/2026-12-29/run-01"
DEST = RUN.parent / "validation-01" / "ranges.csv"


def index(path):
    groups = defaultdict(list)
    with path.open() as source:
        for r in csv.DictReader(source):
            groups[r["domain"], r["temperature_K"], r["method"]].append(r)
    return groups


def ranges():
    scores = index(RUN / "scores.csv")
    results = index(RUN / "domains.csv")
    if set(scores) != set(results) or len(results) != 65:
        raise ValueError("Different panel")
    stream = io.StringIO()
    writer = None
    for key, rows in sorted(scores.items()):
        (entry,) = results[key]
        count = int(entry["reference_count"])
        if count != len(rows) or len({r["velocity"] for r in rows}) != count:
            raise ValueError("Repeated reference")
        record = dict(
            domain=key[0], temperature_K=key[1], method=key[2], refs=count, axis=entry["axis"]
        )
        for metric in ("contact_mae", "rmsf_mae_nm"):
            values = [float(r[metric]) for r in rows]
            if not math.isclose(sum(values) / count, float(entry[metric]), abs_tol=1e-10):
                raise ValueError("Unexpected score")
            record[metric] = entry[metric]
            record[metric + "_min"] = min(values) if count > 1 else None
            record[metric + "_max"] = max(values) if count > 1 else None
        if writer is None:
            writer = csv.DictWriter(stream, fieldnames=record, lineterminator="\n")
            writer.writeheader()
        writer.writerow(record)
    return stream.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    data = ranges()
    if parser.parse_args().check:
        if DEST.read_text() != data:
            raise ValueError("Different spread")
    else:
        DEST.parent.mkdir(exist_ok=True)
        with DEST.open("x") as f:
            f.write(data)
