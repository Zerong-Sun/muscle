"""Reconstruct both released cases from the original PDBs. Use unique registry IDs."""

import sys
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V6 = HERE.parent / "v6"
sys.path.insert(0, str(V6))
from catalog import digest, table, write
from panel import candidates, compare, identity, reference, tmtools


def verify(out):
    rows = table(V6 / "results/2026-12-31/02-audit/exposed.csv")
    assert len(rows) == 49
    catalog = {r["pdb"]: r for r in table(V6 / "catalog.csv")}
    hashes = {r["pdb"]: r["sha"] for p in V6.glob("fetch*.csv") for r in table(p)}
    seqs, ids, coords = reference()
    families = set()
    overlap = []
    for folder in [V6 / "exam", HERE / "reserve"]:
        for r in table(folder / "cases.csv"):
            k, case = r["pdb"], r["case"]
            source = folder / "sealed" / (k + ".pdb")
            assert digest(source) == r["sha"] == hashes[k]
            result, status = candidates(catalog[k], source, r["label"])
            assert status == "ok"
            a, b, s, meta = result
            assert all(str(v) == r[key] for key, v in meta.items())
            assert r["family"] not in families and r["accession"] not in ids
            for side, x in [("public", a), ("sealed", b)]:
                assert np.array_equal(x, np.load(folder / side / (case + ".npy")))
            if folder.name == "reserve":
                assert digest(folder / "public" / (case + ".npy")) == digest(
                    HERE / "issued/public" / (case + ".npy")
                )
                assert not any(compare(s, v)["neighbor"] or s in v or v in s for v in seqs.values())
                sim = max(identity(s, v)[0] for v in seqs.values())
                tm = []
                for v in coords.values():
                    fit = tmtools.tm_align(
                        a * 10,
                        np.ascontiguousarray(v * 10, dtype=float),
                        "X" * len(a),
                        "X" * len(v),
                    )
                    tm.append(max(fit.tm_norm_chain1, fit.tm_norm_chain2))
                assert max(tm) < 0.50 and sim < 0.30
                overlap.append(
                    dict(
                        case=case,
                        pdb=k,
                        family=r["family"],
                        accession=r["accession"],
                        tm_count=len(tm),
                        max_tm=max(tm),
                        sequence_count=len(seqs),
                        max_identity=sim,
                    )
                )
                rows.append(
                    dict(
                        case="v7_" + case,
                        panel="v7",
                        kind=r["label"],
                        source="b3/v7/reserve/cases.csv",
                        start=k + r["start"],
                        target=k + r["target"],
                        family=r["family"],
                        seq_sha=sha256(s.encode()).hexdigest(),
                        start_sha=digest(folder / "public" / (case + ".npy")),
                        target_sha=digest(folder / "sealed" / (case + ".npy")),
                        use="regression_only",
                        training_exposure="unknown",
                    )
                )
            families.add(r["family"])
            ids.add(r["accession"])
            coords[k], seqs[k] = a, s
    assert len(rows) == len({r["case"] for r in rows}) == 51
    write(out / "exposed.csv", rows)
    write(out / "overlap.csv", overlap)


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
