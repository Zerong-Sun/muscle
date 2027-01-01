"""Pre-register the ordered source list before fetching coordinates."""

from pathlib import Path
from collections import defaultdict, Counter
import csv, hashlib, re, sys

HERE = Path(__file__).resolve().parent
B = HERE.parent


def table(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def write(p, rows):
    with p.open("x", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def menu():
    blocked = {r["family"] for r in table(B / "v12/results/2027-01-01/analysis/exposed.csv")}
    out = {}
    for ver in ["v12"]:
        folder = B / ver
        head = table(folder / "catalog.csv")
        log = table(folder / "screen.csv")
        skip = set()
        for goal, kind in [("positive", "nmr"), ("control", "crystal")]:
            queue = sorted(head, key=lambda r: r["kind"] != kind)
            if ver == "v10" and goal == "control":
                queue += sorted(table(folder / "supplement.csv"), key=lambda r: r["kind"] != kind)
            n = sum(int(r.get("count", r.get("records"))) for r in log if r["goal"] == goal)
            skip.update(r["pdb"] for r in queue[:n])
        if ver == "v10":
            head += table(folder / "supplement.csv")
        for r in head:
            if r["pdb"] not in skip and r["family"] not in blocked:
                out[r["pdb"]] = r
    return sorted(out.values(), key=lambda r: (int(r["rank"]), r["pdb"]))


if __name__ == "__main__":
    rows = menu()
    write(HERE / "catalog.csv", rows)
    print(Counter(r["kind"] for r in rows))
    print("catalog.csv", digest(HERE / "catalog.csv"))
