"""Frozen train-only, matched controls for retrospective changes in Tm gaps."""

import csv
import gzip
import hashlib
import io
import json
import subprocess
from collections import Counter
from functools import lru_cache
from pathlib import Path
from statistics import mean

import duckdb
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from properties import multienvironment as bench
from properties.database import digest

HERE = Path(__file__).resolve().parent
CACHE = bench.ROOT / "v6/special/models"
DB = bench.ROOT / "v5/local/properties.duckdb"
SOURCE = "raw/data/subsets/mutation_tm/train.parquet"
META = json.loads((HERE / "coordinates.json").read_text())
OUTSIDE = {"10636860", "25416551"}
REF = {"1737020", "1993203"}
INSERT = {"8889173"}
S2 = Path("properties/sources/v6_audit/frataxin.csv")
S2_LOCK = "0a224dbc08567f51b9b6bc36d636a9fcbd96ebc5a01f3ba374368ab44bfbd934"
AA = ("DE", "KR", "H", "NQST", "AVILMFWY", "CGP")


def load_rows(db):
    inventory = [
        r
        for r in bench.inventory(db)
        if r["status"] == "development" and r["split"] == "train" and r["pmid"] not in OUTSIDE
    ]
    path = bench.ROOT / "v4" / SOURCE
    if digest(path) != bench.SOURCES[SOURCE] or len(inventory) != 948:
        raise ValueError("unexpected upstream training set")
    ids = sorted({i for r in inventory for (i,) in r["rows"]})
    obs = db.execute(
        """select file_row_number,tm,sha256(sequence),sequence,uniprotkb,pdb_ids,pmid,ph
        from read_parquet(?,file_row_number=true)
        where file_row_number in (select unnest(?)) and split='train' order by file_row_number""",
        [str(path), ids],
    ).fetchall()
    lookup, parents, panels = {}, {}, {}
    for i, y, h, seq, acc, pdb, pmid, ph in obs:
        if pmid in OUTSIDE or parents.setdefault(h, (seq, acc, pdb)) != (seq, acc, pdb):
            raise ValueError("inconsistent provenance")
        lookup[i] = (y, h, pmid, ph)
    if digest(S2) != S2_LOCK:
        raise ValueError("S2 transcription changed")
    with S2.open() as f:
        corrected = {int(r["source_row"]): r for r in csv.DictReader(f)}
    if set(corrected) != {i for i, a in lookup.items() if a[2] == "31932621"}:
        raise ValueError("S2 mapping has changed")
    for i, rec in corrected.items():
        if (float(rec["legacy_tm_c"]), float(rec["ph"])) != (lookup[i][0], lookup[i][3]):
            raise ValueError("S2 reference mismatch")
    for r in inventory:
        key = tuple(r[k] for k in bench.KEY + ["low", "high"])
        r["panel"] = panels.setdefault(key, len(panels))
        labels = []
        for (i,), p in zip(r["rows"], [r["low"]] * 2 + [r["high"]] * 2, strict=True):
            y, h, paper, ph = lookup[i]
            if (h, paper, ph) != (r["parent"], r["pmid"], p):
                raise ValueError("unmatched training row")
            labels.append(y)
        a, b, c, d = labels
        r["D"] = (c - d) - (a - b)
        if r["pmid"] == "31932621":
            for (i,), (wt, mut, pos) in zip(r["rows"], [r["ma"], r["mb"]] * 2, strict=True):
                if corrected[i]["mutation"] != f"{wt}{pos}{mut}":
                    raise ValueError("S2 substitution mismatch")
            u, v, w, z = [float(corrected[i]["s2_tm_c"]) for (i,) in r["rows"]]
            r["S2_D"] = (w - z) - (u - v)
    return inventory, parents


@lru_cache(None)
def coordinates(pdb):
    info = META[pdb]
    path = CACHE / f"{pdb}.cif.gz"
    if path.exists():
        data = path.read_bytes()
    else:
        data = subprocess.check_output(
            ["curl", "-fsSL", "--retry", "2", "--max-time", "30", info["archive_url"]]
        )
    cif = gzip.decompress(data)
    if hashlib.sha256(cif).hexdigest() != info["cif_sha256"]:
        raise ValueError("wwPDB file changed, review mapping before updating the snapshot")
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    mm = MMCIF2Dict(io.StringIO(cif.decode()))
    if mm["_entry.id"][0].lower() != pdb:
        raise ValueError("bad PDB ID")
    # First model, auth chain A only, no ligand or neighboring chains.
    columns = "group_PDB auth_asym_id label_entity_id label_atom_id label_seq_id "
    columns += "pdbx_PDB_model_num label_alt_id Cartn_x Cartn_y Cartn_z"
    xyz = {}
    entities = set()
    for kind, chain, entity, atom, index, model, alt, *pos in zip(
        *(mm["_atom_site." + k] for k in columns.split()), strict=True
    ):
        if (kind, chain, atom, model) == ("ATOM", "A", "CA", "1") and alt in (".", "A"):
            xyz[int(index)] = np.array(pos, dtype=float)
            entities.add(entity)
    (entity,) = entities
    idx = mm["_entity_poly.entity_id"].index(entity)
    seq = "".join(mm["_entity_poly.pdbx_seq_one_letter_code_can"][idx].split())
    return seq, xyz, mm["_struct_ref.pdbx_db_accession"]


def mapping(parent, acc, pdb):
    seq, xyz, accessions = coordinates(pdb)
    scores = [
        sum(a != b for a, b in zip(seq, parent[i : i + len(seq)], strict=True))
        for i in range(len(parent) - len(seq) + 1)
    ]
    n = min(scores)
    offsets = [i for i, k in enumerate(scores) if k == n]
    strict = acc in accessions and len(offsets) == 1 and n == 0
    return dict(
        pdb=pdb,
        acc_match=acc in accessions,
        length=len(seq),
        mismatches=n,
        matches=len(offsets),
        strict=strict,
        offsets=offsets,
        xyz=xyz,
        seq=seq,
    )


def map_parent(parent, acc, pdbs):
    choices = [mapping(parent, acc, p) for p in pdbs]
    return min(choices, key=lambda m: (not m["strict"], m["mismatches"] / m["length"], m["pdb"]))


def context(parent, mapping, mutation):
    wt, _, pos = mutation
    if parent[pos - 1] != wt:
        raise ValueError("reference mismatch")
    index = [pos - i for i in mapping["offsets"] if 1 <= pos - i <= mapping["length"]]
    if len(index) != 1 or mapping["mismatches"] / mapping["length"] > 0.03:
        raise ValueError("ambiguous or distant proxy")
    (j,) = index
    seq, xyz = mapping["seq"], mapping["xyz"]
    if seq[j - 1] != wt or j not in xyz or len(xyz) < 7:
        raise ValueError("missing or inconsistent structural site")
    # Six nearest observed alpha carbons in chain A. Use the same eligible neighbors
    # and the same parent identities for the sequence-distance control.
    eligible = [k for k in xyz if k != j]

    def profile(key):
        near = sorted(eligible, key=lambda k: (key(k), k))[:6]
        return np.mean([[float(parent[pos - 1 + (k - j)] in s) for s in AA] for k in near], axis=0)

    direct = sorted(
        (k for k in range(1, len(parent) + 1) if k != pos), key=lambda k: (abs(k - pos), k)
    )[:6]
    sequence = np.mean([[float(parent[k - 1] in s) for s in AA] for k in direct], axis=0)
    return (
        sequence,
        profile(lambda k: abs(k - j)),
        profile(lambda k: np.linalg.norm(xyz[k] - xyz[j])),
    )


def predictors(rows, parents, maps):
    features = []
    cache = {}
    for r in rows:
        h = r["parent"]
        for m in (r["ma"], r["mb"]):
            key = (h, tuple(m))
            if key not in cache:
                cache[key] = context(parents[h][0], maps[h], m)
        a, b = [np.array(cache[h, tuple(r[m])]) for m in ("ma", "mb")]
        span = r["high"] - r["low"]
        seq, matched, space = (a - b) * span
        rule = bench.features(r["ma"], r["mb"], r["low"], r["high"], "rule")

        def interacted(m, profile, span=span):
            wt, mut, _ = m
            delta = [int(mut in s) - int(wt in s) for s in AA]
            return np.outer(delta, profile).ravel() * span

        cross = [interacted(r["ma"], a[k]) - interacted(r["mb"], b[k]) for k in [0, 2]]
        features.append(np.concatenate([rule, seq, space, matched, rule / span, *cross]))
    x = np.stack(features)
    return {
        "zero": x[:, :6] * 0,
        "rule": x[:, :6],
        "sequence": x[:, :12],
        "no_span": x[:, 24:30],
        "matched_sequence": np.column_stack([x[:, :6], x[:, 18:24]]),
        "structure": np.column_stack([x[:, :6], x[:, 12:18]]),
        "both": x[:, :18],
        "sequence_interaction": np.column_stack([x[:, :12], x[:, 30:66]]),
        "structure_interaction": np.column_stack([x[:, :6], x[:, 12:18], x[:, 66:]]),
    }


def evaluate(rows, x):
    target = np.array([r["D"] for r in rows])
    if len(set(r["group"] for r in rows)) < 3 or not np.isfinite(target).all():
        raise ValueError("insufficient eligible folds")
    groups = np.array([r["group"] for r in rows])
    names = {r["group"]: r["cluster"] for r in rows}
    folds = sorted(names)
    assert len(set(names.values())) == len(folds)
    # A fixed comparison matching v5 and nested ridge shrinkage selected on training groups.
    penalties = (np.inf, 100.0, 10.0, 1.0, 0.1)

    def fit(excluded):
        train = ~np.isin(groups, excluded)
        sample = [r for r, use in zip(rows, train, strict=True) if use]
        mats = []
        for lam in penalties:
            if np.isinf(lam):
                mats.append(np.zeros(x.shape[1]))
            else:
                mats.append(
                    bench.train_d(sample, x[train] / np.sqrt(lam), target[train]) / np.sqrt(lam)
                )
        return np.stack(mats).T

    fixed, adaptive, selected = {}, {}, {}
    for g in folds:
        losses = []
        for h in folds:
            if h == g:
                continue
            err = abs(x[groups == h] @ fit([g, h]) - target[groups == h, None])
            subset = [r for r in rows if r["group"] == h]
            losses.append([bench.macro(subset, e) for e in err.T])
        best = int(np.argmin(np.mean(losses, axis=0)))
        test = groups == g
        pred = x[test] @ fit([g])
        subset = [r for r in rows if r["group"] == g]
        name = names[g]
        fixed[name] = bench.macro(subset, abs(pred[:, 3] - target[test]))
        adaptive[name] = bench.macro(subset, abs(pred[:, best] - target[test]))
        selected[name] = "zero" if best == 0 else penalties[best]
    return fixed, adaptive, selected


def statistics(by, zero):
    diff = np.array([e - zero[k] for k, e in by.items()])
    return dict(
        mae_C=mean(by.values()),
        fold_mae_C=by,
        delta_vs_zero_C=float(diff.mean()),
        better_tied_worse=[
            int((diff < -1e-8).sum()),
            int((abs(diff) <= 1e-8).sum()),
            int((diff > 1e-8).sum()),
        ],
    )


def run():
    if digest(DB) != bench.LOCK:
        raise ValueError("unexpected v5")
    with duckdb.connect(str(DB), read_only=True) as db:
        rows, parents = load_rows(db)
        md = db.execute("select count(md_run_id),count(md_contact_fraction) from assays").fetchone()
    maps = {h: map_parent(*v) for h, v in parents.items()}
    audit = []
    for h, m in sorted(maps.items()):
        _, acc, pdbs = parents[h]
        cluster = next(r["cluster"] for r in rows if r["parent"] == h)
        for pdb in pdbs:
            item = mapping(parents[h][0], acc, pdb)
            audit.append(
                dict(
                    cluster=cluster,
                    accession=acc,
                    **{k: v for k, v in item.items() if k not in {"seq", "xyz", "offsets"}},
                    chosen=pdb == m["pdb"],
                    url=META[pdb]["entry_url"],
                )
            )

    def summarize(used):
        features = predictors(used, parents, maps)
        scored = {}
        for mode, x in features.items():
            fixed, adaptive, params = evaluate(used, x)
            if mode == "zero":
                zero = fixed
            scored[mode] = statistics(fixed, zero)
            if mode != "zero":
                scored[mode + "_nested"] = dict(**statistics(adaptive, zero), lambda_by_fold=params)
        return dict(
            n=len(used),
            same_position=sum(r["ma"][2] == r["mb"][2] for r in used),
            active_sequence=sum(bool(x.any()) for x in features["sequence"][:, 6:]),
            active_structure=sum(bool(x.any()) for x in features["structure"][:, 6:]),
            active_structure_interaction=sum(
                bool(x.any()) for x in features["structure_interaction"][:, 12:]
            ),
            groups=len(zero),
            sources=len({r["pmid"] for r in used}),
            training_rows=len({i for r in used for (i,) in r["rows"]}),
            panels=len({r["panel"] for r in used}),
            group_size=dict(sorted(Counter(r["cluster"] for r in used).items())),
            scores=scored,
        )

    clean = [r for r in rows if r["pmid"] not in REF | INSERT]
    cohorts = {
        "scope": rows,
        "without_references": [r for r in rows if r["pmid"] not in REF],
        "legacy_mixed": clean,
        "screened_s2": [dict(r, D=r.get("S2_D", r["D"])) for r in clean],
        "without_mixed_protocol": [r for r in clean if r["pmid"] != "31932621"],
        "unique_exact": [r for r in clean if maps[r["parent"]]["strict"]],
    }
    out = dict(
        v5_sha256=bench.LOCK,
        s2_sha256=S2_LOCK,
        upstream_sha256=bench.SOURCES[SOURCE],
        excluded=sorted(OUTSIDE),
        reference_flags=sorted(REF),
        insert_flags=sorted(INSERT),
        md_in_assays=dict(run_ids=md[0], contacts=md[1]),
        cohorts={name: summarize(used) for name, used in cohorts.items()},
    )
    for key, data in out["cohorts"].items():
        print(
            key,
            data["n"],
            data["groups"],
            {k: round(v["mae_C"], 4) for k, v in data["scores"].items()},
        )
    return out, audit


if __name__ == "__main__":
    report, audit = run()
    bench.save(HERE / "results.json", report)
    with (HERE / "structures.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(audit[0]))
        writer.writeheader()
        writer.writerows(audit)
    table = []
    for cohort, sub in report["cohorts"].items():
        for model, metrics in sub["scores"].items():
            for group, error in metrics["fold_mae_C"].items():
                table.append(
                    dict(
                        cohort=cohort,
                        model=model,
                        group_id=group,
                        comparisons=sub["group_size"][group],
                        mae_c=error,
                        zero_mae_c=sub["scores"]["zero"]["fold_mae_C"][group],
                        penalty=metrics.get("lambda_by_fold", {}).get(
                            group, 1 if model != "zero" else "zero"
                        ),
                    )
                )
    with (HERE / "folds.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(table[0]))
        writer.writeheader()
        writer.writerows(table)
