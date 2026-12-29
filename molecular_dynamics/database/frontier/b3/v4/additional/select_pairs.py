"""Enumerate eligible pairs in archived C-alpha and SEQRES records."""

import hashlib
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from judge import squared_errors
from neighbors import scan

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


def records(k, raw):
    seq = defaultdict(list)
    rec = defaultdict(list)
    for line in raw.decode("ascii").splitlines():
        if line.startswith("SEQRES"):
            seq[line[11]] += line[19:].split()
        if (
            line.startswith("ATOM  ")
            and line[12:16] == " CA "
            and line[16] in " A"
            and float(line[54:60]) > 0
        ):
            rec[line[21]].append(line)
    for c, s in sorted(seq.items()):
        rows = rec[c]
        ids = [int(line[22:26]) for line in rows]
        aa = [line[17:20] for line in rows]
        xyz = np.array([[float(line[i : i + 8]) / 10 for i in (30, 38, 46)] for line in rows])
        n = len(aa)
        missing = len(s) - n
        err = "ok"
        off = -1
        if n < 140 or len(s) > 590 or missing > 40:
            err = "length"
        elif any(a not in AA for a in s):
            err = "noncanonical"
        elif any(line[26] != " " for line in rows) or not np.all(np.diff(ids) > 0):
            err = "numbering"
        else:
            offsets = [
                i
                for i in range(missing + 1)
                if i <= 20 and missing - i <= 20 and aa == s[i : i + n]
            ]
            if len(offsets) != 1:
                err = "not_contiguous"
            else:
                off = offsets[0]
        full = "".join(AA.get(a, "X") for a in s)
        row = dict(
            chain=k + c,
            n_seqres=len(s),
            n_ca=n,
            first=ids[0] if ids else "",
            last=ids[-1] if ids else "",
            left=off if off >= 0 else "",
            right=missing - off if off >= 0 else "",
            seq_sha256=sha(full.encode()),
            result=err,
        )
        yield row, (full, off, xyz)


def geometry(x):
    adj = np.linalg.norm(np.diff(x, axis=0), axis=1)
    if not (adj.min() >= 0.28 and adj.max() <= 0.40):
        return "spacing"
    i, j = np.triu_indices(len(x), 2)
    if np.linalg.norm(x[i] - x[j], axis=1).min() <= 0.25:
        return "clash"
    return "ok"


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
        0.15 <= rms <= 0.60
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


def plan():
    for line in (HERE / "plan.sha256").read_text().splitlines():
        checksum, name = line.split("  ")
        assert sha((HERE / name).read_bytes()) == checksum
    rows = [row.split() for row in (HERE / "families.txt").read_text().splitlines()]
    return {r[0]: r[1:] for r in rows}


def connected(raw, chain, off, n):
    atoms = {}
    ca = []
    for r in raw.decode("ascii").splitlines():
        if r.startswith("ATOM  ") and r[21] == chain and r[16] in " A" and float(r[54:60]) > 0:
            atom = r[12:16].strip()
            atoms[r[22:27], atom] = np.array([float(r[i : i + 8]) / 10 for i in (30, 38, 46)])
            if atom == "CA":
                ca.append(r[22:27])
    section = ca[off : off + n]
    if len(section) != n or not all(
        (rid, at) in atoms for rid in section for at in ("N", "C", "CA")
    ):
        return False
    return all(
        0.10 <= np.linalg.norm(atoms[a, "C"] - atoms[b, "N"]) <= 0.17
        for a, b in zip(section[:-1], section[1:], strict=True)
    )


def choose(files):
    groups = plan()
    chain_data = {}
    chains = []
    pairs = []
    targets = []
    controls = []
    frames = {}
    assert set(files) == {entry for members in groups.values() for entry in members}
    for order, (family, entries) in enumerate(groups.items()):
        keys = []
        for k in entries:
            for row, data in records(k, files[k]):
                keys.append(row["chain"])
                chains.append(row)
                if row["result"] == "ok":
                    chain_data[row["chain"]] = data
        for a, b in combinations([k for k in keys if k in chain_data], 2):
            info = dict(
                family=family,
                A=a,
                B=b,
                n="",
                left="",
                right="",
                rms_nm="",
                lost="",
                gained="",
                retained="",
                middle="",
                label="",
                reason="",
            )
            pairs.append(info)
            s, off, x = chain_data[a]
            t, pos, y = chain_data[b]
            if s != t:
                info["reason"] = "different_sequence"
                continue
            start = max(off, pos)
            stop = min(len(x) + off, len(y) + pos)
            n = stop - start
            info.update(n=n, left=start, right=len(s) - stop)
            if not 140 <= n <= 550:
                info["reason"] = "length"
                continue
            x = x[start - off : stop - off]
            y = y[start - pos : stop - pos]
            status = [geometry(z) for z in (x, y)]
            if status != ["ok", "ok"]:
                info["reason"] = "/".join(status)
                continue
            info.update(pair(x, y))
            label = info["label"]
            rms = float(info["rms_nm"])
            if label == "other":
                info["reason"] = "geometry"
                continue
            if label == "control" and rms < 0.001:
                info["reason"] = "copy"
                continue
            if not (
                connected(files[a[:4]], a[4], start - off, n)
                and connected(files[b[:4]], b[4], start - pos, n)
            ):
                info["reason"] = "backbone"
                continue
            frames[a, b] = (s[start:stop], x, y, s)
            info["reason"] = "reserve"
            same = a[:4] == b[:4]
            full = n == len(s)
            if label == "positive":
                targets.append(((rms > 0.30, order, not same, not full, len(pairs)), info))
            else:
                controls.append(((not same, not full, rms < 0.01, order, len(pairs)), info))
    used = set()
    winners = []
    comparisons = []

    def eligible(row):
        a, b = row["A"], row["B"]
        seq = frames[a, b][-1]
        lookup = {r["A"]: frames[r["A"], r["B"]][-1] for r in winners}
        check = scan
        hits = check(seq) + check(seq, lookup)
        comparisons.extend(dict(A=a, B=b, prior=name, **result) for name, result in hits)
        if any(result["neighbor"] for name, result in hits):
            row["reason"] = "neighbor"
            return False
        return True

    for _, row in sorted(targets):
        if len(winners) >= 5:
            break
        if row["family"] in used or not eligible(row):
            continue
        used.add(row["family"])
        winners.append(row)
    count = len(winners)
    median = np.median([row["n"] for row in winners]) if winners else 0
    for _, row in sorted(controls, key=lambda k: (*k[0][:3], abs(k[1]["n"] - median), *k[0][3:])):
        if len(winners) == count + 3:
            break
        if row["family"] in used or not eligible(row):
            continue
        used.add(row["family"])
        winners.append(row)

    def key(row):
        return sha(frames[row["A"], row["B"]][0].encode())

    cases = []
    chosen = {}
    for i, row in enumerate(sorted(winners, key=key), 1):
        name = f"a{i:02}"
        row["reason"] = name
        cases.append(
            dict(case=name, **{k: v for k, v in row.items() if k != "reason"}, seq_sha256=key(row))
        )
        chosen[name] = frames[row["A"], row["B"]]
    return chains, pairs, cases, chosen, comparisons
