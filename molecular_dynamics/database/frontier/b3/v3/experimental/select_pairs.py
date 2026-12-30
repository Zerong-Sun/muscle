"""Enumerate eligible pairs in archived C-alpha and SEQRES records."""

import hashlib
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from judge import squared_errors

HERE = Path(__file__).resolve().parent
AA = dict(
    zip(
        "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
        "ACDEFGHIKLMNPQRSTVWY",
        strict=True,
    )
)


def sha(x):
    return hashlib.sha256(x).hexdigest()


def residues(raw):
    rec = defaultdict(list)
    seq = defaultdict(list)
    model = 1
    for line in raw.decode("ascii").splitlines():
        if line.startswith("MODEL "):
            model = int(line[6:])
        elif line.startswith("SEQRES"):
            seq[line[11]] += line[19:].split()
        elif line.startswith("ATOM  ") and line[12:16] == " CA " and line[16] in " A":
            rec[line[21], model].append(line)
    for (chain, m), ca in sorted(rec.items()):
        spec = seq[chain]
        seq_ca = [line[17:20] for line in ca]
        ix = np.array([int(line[22:26]) for line in ca])
        xyz = np.array([[float(line[i : i + 8]) / 10 for i in (30, 38, 46)] for line in ca])
        error = ""
        if not 35 <= len(ix) <= 270:
            error = "length"
        elif seq_ca != spec or any(s not in AA for s in spec):
            error = "SEQRES"
        elif not (np.diff(ix) == 1).all() or any(line[26] != " " for line in ca):
            error = "numbering"
        else:
            adj = np.linalg.norm(np.diff(xyz, axis=0), axis=1)
            u, v = np.triu_indices(len(ix), 2)
            if adj.min() < 0.28 or adj.max() > 0.40:
                error = "spacing"
            elif np.linalg.norm(xyz[u] - xyz[v], axis=1).min() <= 0.25:
                error = "clash"
        yield chain, m, ix[0], "".join(AA.get(s, "X") for s in seq_ca), xyz, error


def pair(x, y):
    delta = np.sqrt(squared_errors(x[None], y)[0])
    rms = np.sqrt(np.mean(delta**2))
    i, j = np.triu_indices(len(x) - 6, 4)
    a, b = (np.linalg.norm(c[i + 3] - c[j + 3], axis=1) for c in (x, y))
    lost = ((a <= 0.77) & (b >= 0.83)).sum()
    gained = ((a >= 0.83) & (b <= 0.77)).sum()
    retained = (b[a <= 0.77] <= 0.95).mean()
    border = int(np.ceil(len(x) * 0.15)) - 3
    fraction = np.sum(delta[border:-border] ** 2) / np.sum(delta**2) if rms > 1e-9 else 0
    label = "other"
    if rms <= 0.03 and delta.max() < 0.10:
        label = "control"
    if (
        0.15 <= rms <= 0.30
        and (delta >= 0.15).sum() >= 4
        and lost + gained >= 3
        and retained >= 0.70
    ):
        label = "positive"
    return dict(
        rms_nm=f"{rms:.6f}",
        lost=lost,
        gained=gained,
        retained=f"{retained:.6f}",
        middle=f"{fraction:.6f}",
        label=label,
    )


def collect(files):
    valid = defaultdict(list)
    status = []
    for k, raw in files:
        for c, m, index, seq, x, error in residues(raw):
            status.append(
                dict(pdb=k, chain=c, model=m, first=index, n=len(seq), reason=error or "ok")
            )
            if not error:
                valid[seq].append((k, c, m, x))
    return valid, status


def compare(valid):
    for seq, traces in valid.items():
        for (a, c, i, x), (b, d, j, y) in combinations(traces, 2):
            if a == b and i != j and c != d:
                continue
            if a == b and i == j and i != 1:
                continue
            if a != b and (i != 1 or j != 1):
                continue
            yield dict(A=a + c + str(i), B=b + d + str(j), n=len(seq), **pair(x, y))
