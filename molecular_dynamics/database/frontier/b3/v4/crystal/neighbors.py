"""Screen sequence overlap with public inputs before accepting candidates."""

import csv
import hashlib
import json
import tarfile
from functools import cache, lru_cache
from pathlib import Path

from Bio import Align
from Bio.Align import substitution_matrices
from Bio.SeqUtils import seq1

HERE = Path(__file__).resolve().parent
B3 = HERE.parent.parent


def digest(seq):
    return hashlib.sha256(seq.encode()).hexdigest()


def table(p):
    with p.open() as handle:
        return list(csv.DictReader(handle))


def seqres(path, pdb, chain):
    with tarfile.open(B3 / path / "sealed/sources.tar.gz", "r:gz") as ar:
        raw = ar.extractfile(pdb + ".pdb").read().decode("ascii").splitlines()
    names = [
        a
        for line in raw
        if line.startswith("SEQRES") and line[11] == chain
        for a in line[19:].split()
    ]
    assert names, pdb
    return seq1(
        "".join(names), custom_map={"MSE": "M", "HYP": "P", "MLY": "K", "TPO": "T", "SEP": "S"}
    )


@lru_cache(maxsize=1)
def previous():
    seqs = {}
    for item in json.loads(
        (B3 / "../a1/v1/results/2026-12-29/run-01/public/split.json").read_text()
    )["cases"]:
        seqs[item["id"]] = item["sequence"]
    panels = {"q": "v1/panel", "m": "v1/midrange", "x": "v1/replication", "t": "v2/heldout"}
    for r in table(B3 / "v2/overlap/chain_hashes.csv"):
        code = r["id"]
        seq = seqres(panels[code[0]], *r["pdb_chain"].split("."))
        assert digest(seq) == r["seq_sha256"], (code, seq)
        seqs[code] = seq
    for panel in ("v3/experimental", "v3/domains"):
        for row in table(B3 / panel / "cases.csv"):
            seqs[row["case"]] = seqres(panel, row["A"][:4], row["A"][4])
    lines = (B3 / "v2/atomic/reference/public/start.pdb").read_text().splitlines()
    seqs["v2-atomic"] = seq1(
        "".join(
            line[17:20] for line in lines if line.startswith("ATOM  ") and line[12:16] == " CA "
        )
    )
    assert len(seqs) == 54
    return seqs


aligner = Align.PairwiseAligner(mode="local")
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5


@cache
def compare(x, y):
    best = aligner.align(x, y)[0]
    i, j = best.indices
    paired = (i >= 0) & (j >= 0)
    n = int(paired.sum())
    identical = sum(x[a] == y[b] for a, b in zip(i[paired], j[paired], strict=True))
    coverage = n / min(len(x), len(y))
    frac = identical / n
    return dict(
        n_aligned=n,
        n_identical=identical,
        coverage=f"{coverage:.6f}",
        identity=f"{frac:.6f}",
        neighbor=int(coverage >= 0.70 and frac >= 0.25),
    )


def scan(seq, old=None):
    return [(key, compare(seq, s)) for key, s in (previous() if old is None else old).items()]


if __name__ == "__main__":
    print("Loaded", len(previous()), "public starts")


@cache
def randomization(x, y):
    import numpy as np

    rng = np.random.Generator(np.random.PCG64(int(digest(x + y)[:16], 16)))
    score = aligner.score(x, y)
    data = np.frombuffer(y.encode("ascii"), dtype="S1")
    count = sum(
        aligner.score(x, rng.permutation(data).tobytes().decode("ascii")) >= score
        for _ in range(199)
    )
    return dict(score=score, exceed=count, tail=(count + 1) / 200)


def permutation_scan(seq, old=None):
    old = previous() if old is None else old
    result = []
    for k, raw in scan(seq, old):
        test = {"score": "", "exceed": "", "tail": ""}
        hit = raw["neighbor"]
        if hit:
            test = randomization(seq, old[k])
            hit = int(test["tail"] <= 0.01)
        result.append((k, dict(**raw, **test, confirmed=hit)))
    return result
