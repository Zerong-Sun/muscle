"""Combine released case fingerprints only. Never read the reserve."""
from hashlib import sha256
from pathlib import Path
import sys

from catalog import B, HERE, digest, table, write
from panel import candidates


def released():
    old = table(B.parent / "a1/v2/results/2026-12-31/01-p0/a1_exposed.csv")
    fields = list(old[0])[:12]
    rows = [{k: rec[k] for k in fields} for rec in old]
    catalog = {r["pdb"]: r for r in table(HERE / "catalog.csv")}
    exam = HERE / "exam"
    for r in table(exam / "cases.csv"):
        pdb, case = r["pdb"], r["case"]
        source = exam / "sealed" / (pdb + ".pdb")
        assert digest(source) == r["sha"]
        result, status = candidates(catalog[pdb], source, r["label"])
        assert status == "ok"
        sequence = result[2]
        rows.append(dict(
            case=case, panel="v6", kind=r["label"], source="b3/v6/exam/cases.csv",
            start=pdb + r["start"], target=pdb + r["target"], family=r["family"],
            seq_sha=sha256(sequence.encode()).hexdigest(),
            start_sha=digest(exam / "public" / (case + ".npy")),
            target_sha=digest(exam / "sealed" / (case + ".npy")),
            use="regression_only", training_exposure="unknown",
        ))
    assert len(rows) == len({r["case"] for r in rows}) == 49
    assert all(r["use"] == "regression_only" for r in rows)
    return rows


if __name__ == "__main__":
    write(Path(sys.argv[1]), released())
