"""Reconcile only the five released sources. Do not open the reserve."""

import sys
from collections import Counter
from pathlib import Path

import numpy as np
from catalog import HERE, digest, table, write
from panel import candidates, compare, identity, reference, tmtools


def verify():
    catalog = {r["pdb"]: r for r in table(HERE / "catalog.csv")}
    hashes = {r["pdb"]: r["sha"] for p in HERE.glob("fetch*.csv") for r in table(p)}
    assert set(hashes) == set(catalog) and len(catalog) == 320
    seqs, ids, coords = reference()
    accepted = set()
    rows = []
    for rec in table(HERE / "exam/cases.csv"):
        k = rec["pdb"]
        src = HERE / "exam/sealed" / (k + ".pdb")
        assert hashes[k] == digest(src) == rec["sha"]
        result, status = candidates(catalog[k], src, rec["label"])
        assert status == "ok"
        a, b, s, m = result
        assert m["accession"] not in ids and m["family"] not in accepted
        assert all(str(value) == rec[key] for key, value in m.items())
        for d, x in (("public", a), ("sealed", b)):
            assert np.array_equal(x, np.load(HERE / "exam" / d / (rec["case"] + ".npy")))
        assert not any(compare(s, old)["neighbor"] or s in old or old in s for old in seqs.values())
        sim = max(identity(s, old)[0] for old in seqs.values())
        assert sim < 0.30
        tm = []
        for other in coords.values():
            fit = tmtools.tm_align(
                a * 10,
                np.ascontiguousarray(other * 10, dtype=float),
                "X" * len(a),
                "X" * len(other),
            )
            tm.append(max(fit.tm_norm_chain1, fit.tm_norm_chain2))
        assert max(tm) < 0.50
        rows.append(
            dict(
                case=rec["case"],
                tm_count=len(tm),
                max_tm=max(tm),
                sequence_count=len(seqs),
                max_identity=sim,
                family=m["family"],
                accession=m["accession"],
            )
        )
        ids.add(m["accession"])
        accepted.add(m["family"])
        coords[k] = a
        seqs[k] = s
    return rows


if __name__ == "__main__":
    write(Path(sys.argv[1]), verify())
    if len(sys.argv) > 2:
        c = Counter((r["goal"], r["reason"]) for r in table(Path(sys.argv[2]) / "screen.csv"))
        write(
            HERE / "screen.csv",
            [dict(goal=k, reason=j, records=n) for (k, j), n in sorted(c.items())],
        )
