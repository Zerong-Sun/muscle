"""Evaluation-side deterministic eligibility. Only aggregate counts go to stdout."""

import json, sys, shutil, re, time, hashlib, secrets
from pathlib import Path
from itertools import combinations
from collections import Counter
import numpy as np
import tmtools
from catalog import B, HERE, table, write, digest

sys.path[:0] = [
    str(B.parent.parents[2]),
    str(B / "v3/experimental"),
    str(B / "v4/additional"),
    str(B / "v1"),
]
from select_pairs import residues, pair
from neighbors import previous, seqres, compare
from molecular_dynamics.database.frontier.a4.v1.groups import identity
from model import Geometry


def reference():
    seqs = previous()
    for r in table(B / "v4/additional/cases.csv"):
        seqs[r["case"]] = seqres("v4/additional", r["A"][:4], r["A"][4])
    for r in table(B.parent / "a4/v1/inputs/panel.csv"):
        seqs[r["domain"]] = r["sequence"]
    ids = {
        k for r in table(B.parent / "a4/v1/inputs/accessions.csv") for k in r["uniprot"].split("|")
    }
    coords = {}
    for p in sorted(B.glob("v[1-4]/**/public/*.npy")):
        arr = np.load(p)
        if arr.ndim == 2 and arr.shape[1] == 3:
            coords[p.stem] = arr
    for r in json.loads(
        (B.parent / "a1/v1/results/2026-12-29/run-01/public/split.json").read_text()
    )["cases"]:
        coords[r["id"]] = np.array(r["a_nm"])
    coords.update(dict(np.load(B.parent / "a4/v1/inputs/starts.npz")))
    for panel in (
        "v6/exam",
        "v7/reserve",
        "v8/exam",
        "v9/exam",
        "v10/exam",
        "v11/exam",
        "v12/exam",
    ):
        for r in table(B / panel / "cases.csv"):
            k = r["pdb"]
            raw = (B / panel / "sealed" / (k + ".pdb")).read_bytes()
            seqs[k] = next(m[3] for m in residues(raw) if m[0] + str(m[1]) == r["start"])
            coords[k] = np.load(B / panel / "public" / (r["case"] + ".npy"))
            ids.add(r["accession"])
    return seqs, ids, coords


def check_species(lines, chains):
    def groups(tag):
        full = " ".join(line[10:].strip() for line in lines if line.startswith(tag))
        return {g.split(";")[0].strip(): g for g in full.split("MOL_ID:")[1:]}

    sources = groups("SOURCE")
    valid = set()
    for k, entry in groups("COMPND").items():
        info = sources.get(k, "")
        if "SYNTHETIC: YES" in info:
            continue
        if not re.search(r"(?:^|;\s*)ORGANISM_TAXID: (?:9606|10090|4932|559292)(?:;|$)", info):
            continue
        match = re.search(r"CHAIN: ([A-Za-z0-9, ]+)", entry)
        if match:
            valid.update(v.strip() for v in match[1].split(","))
    return set(chains) <= valid


def candidates(r, p, goal):
    raw = p.read_bytes()
    lines = raw.decode("ascii").splitlines()
    if (";" in r["species"] or "S288C" in r["species"].upper()) and not check_species(
        lines, r["chains"]
    ):
        return None, "source_chain"
    ids = {
        l[33:41].strip()
        for l in lines
        if l.startswith("DBREF ") and l[12] in r["chains"] and l[26:32].strip() == "UNP"
    }
    if len(ids) != 1:
        return None, "accession"
    bad = {
        (l[21], int(l[22:26]))
        for l in lines
        if l.startswith("ATOM  ") and l[12:16] == " CA " and float(l[54:60]) <= 0
    }
    valid = [
        x
        for x in residues(raw)
        if x[0] in r["chains"]
        and not x[-1]
        and 45 <= len(x[3]) <= 105
        and not any(c == x[0] for c, _ in bad)
    ]
    for u, v in combinations(valid, 2):
        if u[3] != v[3] or (u[1] != v[1] and u[0] != v[0]):
            continue
        if u[0] != v[0] and (u[1] != 1 or v[1] != 1):
            continue
        a, b = u[4], v[4]
        m = pair(a, b)
        if m["label"] != goal:
            continue
        try:
            legal, ret, ch, dist = Geometry(a).features(b)
        except ValueError:
            continue
        if not legal:
            continue
        if goal == "positive" and (
            float(m["middle"]) < 0.70 or ch < 3 or ret < 0.70 or not 0.15 <= dist <= 0.30
        ):
            continue
        if goal == "control" and not 0.001 <= dist <= 0.03:
            continue
        return (
            a,
            b,
            u[3],
            dict(
                **r, accession=next(iter(ids)), start=u[0] + str(u[1]), target=v[0] + str(v[1]), **m
            ),
        ), "ok"
    return None, "no_eligible_pair"


def screen(src, out, prior):
    start = time.perf_counter()
    out.mkdir()
    assert digest(HERE / "catalog.csv") == (HERE / "inputs.txt").read_text().split()[-1]
    seqs, ids, coords = reference()
    hist = len(coords)
    # Validate the previous custodian seal before introducing its withheld pair.
    base = prior / "exam"
    lock = (HERE / "initial.txt").read_text().splitlines()[1].split()[2]
    assert digest(base / "seal.sha256") == lock
    for line in (base / "seal.sha256").read_text().splitlines():
        h, name = line.split(maxsplit=1)
        assert digest(base / name) == h
    used = set()
    catalog = table(HERE / "supplement.csv")
    assert digest(HERE / "supplement.csv") == (HERE / "more.txt").read_text().split()[-1]
    logs, chosen, comp = [], [], []
    prior_sources = {}
    for r in table(base / "cases.csv"):
        k = r["pdb"]
        path = base / "sealed" / (k + ".pdb")
        assert digest(path) == r["sha"]
        a, b = [np.load(base / side / (r["case"] + ".npy")) for side in ["public", "sealed"]]
        seqs[k] = next(m[3] for m in residues(path.read_bytes()) if m[0] + str(m[1]) == r["start"])
        coords[k] = a
        ids.add(r["accession"])
        used.add(r["family"])
        prior_sources[k] = path
        chosen.append((a, b, {n: v for n, v in r.items() if n != "case"}, False))
    assert sorted(m["label"] for _, _, m, _ in chosen) == ["control"] * 3 + ["positive"] * 3
    sources = {r["pdb"]: r for f in sorted(src.glob("fetch-extra.csv")) for r in table(f)}
    assert len(sources) == len(catalog)
    for goal, priority, quota in [("positive", "nmr", 2), ("control", "crystal", 1)]:
        count = 0
        queue = sorted(catalog, key=lambda x: x["kind"] != priority)
        for r in queue:
            k = r["pdb"]
            tag = dict(pdb=k, goal=goal)

            def reject(reason):
                logs.append(dict(**tag, reason=reason))

            if r["family"] in used:
                reject("family")
                continue
            p = src / (k + ".pdb")
            if not sources[k]["sha"]:
                reject("download")
                continue
            assert digest(p) == sources[k]["sha"]
            item, reason = candidates(r, p, goal)
            if not item:
                reject(reason)
                continue
            a, b, seq, meta = item
            if meta["accession"] in ids:
                reject("accession_seen")
                continue
            local = [compare(seq, s)["neighbor"] for s in seqs.values()]
            ident = max(identity(seq, s)[0] for s in seqs.values())
            if any(local) or ident >= 0.30 or any(seq in s or s in seq for s in seqs.values()):
                reject("sequence")
                continue
            near = False
            for name, x in coords.items():
                if min(len(x), len(a)) < 6:
                    continue
                tm = tmtools.tm_align(
                    a * 10, np.ascontiguousarray(x * 10, dtype=float), "X" * len(a), "X" * len(x)
                )
                comp.append(dict(pdb=k, prior=name, tm1=tm.tm_norm_chain1, tm2=tm.tm_norm_chain2))
                if max(tm.tm_norm_chain1, tm.tm_norm_chain2) >= 0.50:
                    near = True
                    break
            if near:
                reject("structure")
                continue
            if any(len(a) == len(o[0]) for o in chosen):
                from judge import squared_errors

                if any(
                    len(a) == len(o[0])
                    and min(
                        np.sqrt(squared_errors(a[None], o[1]).mean()),
                        np.sqrt(squared_errors(o[0][None], b).mean()),
                    )
                    <= 0.14
                    for o in chosen
                ):
                    reject("cross_case")
                    continue
            chosen.append(
                (
                    a,
                    b,
                    dict(
                        **meta,
                        n=len(a),
                        max_identity=ident,
                        seq_count=len(seqs),
                        tm_count=len(coords),
                        sha=sources[k]["sha"],
                        url=sources[k]["url"],
                    ),
                    count >= quota - 1,
                )
            )
            seqs[k] = seq
            coords[k] = a
            used.add(r["family"])
            ids.add(meta["accession"])
            reject("selected")
            count += 1
            if count == quota:
                break
    write(out / "screen.csv", logs)
    if comp:
        write(out / "align.csv", comp)
    print("prior starts", hist, "attempts", len(logs), "eligible", len(chosen), flush=True)
    for reserve, name in [(False, "exam"), (True, "reserve")]:
        path = out / name
        parts = [r for r in chosen if r[-1] == reserve]
        if not parts:
            continue
        secrets.SystemRandom().shuffle(parts)
        (path / "sealed").mkdir(parents=True)
        (path / "public").mkdir()
        cases = []
        for i, (a, b, m, _) in enumerate(parts, 1):
            uid = "y%02d" % i
            np.save(path / "public" / (uid + ".npy"), a)
            np.save(path / "sealed" / (uid + ".npy"), b)
            cases.append(dict(case=uid, **m))
            shutil.copyfile(
                prior_sources.get(m["pdb"], src / (m["pdb"] + ".pdb")),
                path / "sealed" / (m["pdb"] + ".pdb"),
            )
        write(path / "cases.csv", cases)
        judge = (B / "v4/replicas/judge.py").read_text()
        judge = re.sub(
            r"if case_id not in .*:",
            f"if case_id not in {tuple(r['case'] for r in cases)!r}:",
            judge,
        )
        (path / "judge.py").write_text(judge)
        seal = "".join(
            f"{digest(p)}  {p.relative_to(path)}\n" for p in sorted(path.rglob("*")) if p.is_file()
        )
        (path / "seal.sha256").write_text(seal)
        print(
            name, len(cases), digest(path / "seal.sha256"), len(set(m["label"] for m in cases)) == 2
        )
    print("seconds", time.perf_counter() - start)


if __name__ == "__main__":
    screen(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]))
