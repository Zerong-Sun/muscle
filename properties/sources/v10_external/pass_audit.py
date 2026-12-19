"""Independent read-back of published functional directions, aggregated only."""

import csv
import hashlib
from pathlib import Path

import pymupdf

ROOT = Path(__file__).resolve().parent


def audit():
    with (ROOT / "documents.csv").open() as f:
        (rec,) = [
            r
            for r in csv.DictReader(f)
            if r["pmcid"] == "PMC13042536" and r["kind"] == "supplement"
        ]
    path = Path(rec["local_file"])
    assert hashlib.sha256(path.read_bytes()).hexdigest() == rec["sha256"]
    with pymupdf.open(path) as doc:
        lines = [x.strip() for i in (31, 32) for x in doc[i].get_text().splitlines() if x.strip()]
    i = lines.index("Predicted stabilizing mutants")
    j = lines.index("Predicted destabilizing mutants")

    def rows(lines):
        assert len(lines) % 3 == 0
        return [
            (lines[h], float(lines[h + 2].split("±")[0]), float(lines[h + 2].split("±")[1]))
            for h in range(0, len(lines), 3)
        ]

    ref, *pos = rows(lines[i + 1 : j])
    neg = rows(lines[j + 1 :])
    assert ref[1:] == (20.7, 0.4) and len(pos) == len(neg) == 34
    assert len({r[0] for r in pos + neg}) == 68
    values = [(lab, x, e) for lab, data in [(1, pos), (-1, neg)] for _, x, e in data]

    def counts(scope, values):
        up = sum(x > ref[1] for _, x, e in values)
        down = sum(x < ref[1] for _, x, e in values)
        hits = sum((x - ref[1]) * label > 0 for label, x, e in values)
        overlap = sum(abs(x - ref[1]) <= e + ref[2] + 1e-9 for _, x, e in values)
        return dict(
            pmcid=rec["pmcid"],
            scope=scope,
            n=len(values),
            higher=up,
            lower=down,
            equal=len(values) - up - down,
            hits=hits,
            accuracy=hits / len(values),
            error_bars_overlap=overlap,
            locator="Supplement Table S3 pp32–33",
        )

    result = [
        counts("predicted_up", values[:34]),
        counts("predicted_down", values[34:]),
        counts("all", values),
    ]
    return result


if __name__ == "__main__":
    rows = audit()
    with (ROOT / "pass.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
