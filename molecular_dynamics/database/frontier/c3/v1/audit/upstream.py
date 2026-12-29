"""Cross-check B1 exploratory regroupings and B3 clock flags after the C3 freeze."""

import argparse
import csv
import hashlib
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SPLITS = ROOT / "b1/v1/results/2026-12-29/04-resplit/splits.csv"
VALIDATION = ROOT / "b3/v1/results/2026-12-29/r01/scores/validation.csv"


def summary(source):
    with source.open() as stream:
        rows = list(csv.DictReader(stream))
    if source == SPLITS:
        assert all(r["passes_all"] in ("True", "False") for r in rows)
        count = Counter(r["case"] for r in rows)
        passed = Counter(r["case"] for r in rows if r["passes_all"] == "True")
        assert not any(r["original"] == r["passes_all"] == "True" for r in rows)
        reason = "posthoc_repartition"
    else:
        assert all(r["valid_time"] == "False" for r in rows)
        count, passed = Counter(r["case"] for r in rows), Counter()
        reason = "valid_time_false"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    for case in sorted(count):
        yield [
            str(source.relative_to(ROOT)),
            digest,
            case,
            str(count[case]),
            str(passed[case]) if source == SPLITS else "",
            reason,
            "False",
        ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    data = [
        ["file", "sha256", "case", "records", "passes_all", "reason", "release_time"],
        *summary(SPLITS),
        *summary(VALIDATION),
    ]
    if args.out:
        with args.out.open("x", newline="") as stream:
            csv.writer(stream, lineterminator="\n").writerows(data)
    else:
        with (HERE / "2026-12-29/upstream.csv").open() as stream:
            assert list(csv.reader(stream)) == data
    print("Checked", len(data) - 1, "groups")
