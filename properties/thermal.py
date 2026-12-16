"""A pinned, separate ΔTm benchmark. No functional or chemical labels are imputed."""

import argparse
import json
from pathlib import Path

import duckdb
import numpy as np

from .database import digest

REV = "2b198600cdaa759bb32caf211d091cf255b4bf94"
HASHES = {
    "train": "49fa0a69750c808d34eee63fe40f370e8ebcc5d454ca770b9795af8a66918d2b",
    "validation": "f2437ab356e1bc4262d4894dbeb88670115ae590cbdadadadf4140324b8c6614",
    "test": "2f230b6f8c7212a6d0cce4bd1e23cb2c2a7baf5ef33f07c3db871a7ace5cdc7e",
}
AA = "ACDEFGHIKLMNPQRSTVWY"
HYDRO = dict(
    zip(
        AA,
        [
            1.8,
            2.5,
            -3.5,
            -3.5,
            2.8,
            -0.4,
            -3.2,
            4.5,
            -3.9,
            3.8,
            1.9,
            -3.5,
            -1.6,
            -3.5,
            -4.5,
            -0.8,
            -0.7,
            4.2,
            -0.9,
            -1.3,
        ],
        strict=True,
    )
)
PK = {"D": 3.67, "E": 4.25, "H": 6.54, "C": 8.55, "Y": 9.84, "K": 10.40}


def charge(a, ph):
    if a not in PK:
        return float(a == "R")
    return 1 / (1 + 10 ** (ph - PK[a])) - int(a in "DECY")


def load(db, folder, github=None):
    paths = []
    for part, expected in HASHES.items():
        path = folder / "data/subsets/mutation_dtm" / (part + ".parquet")
        if digest(path) != expected:
            raise ValueError("FireProtDB2 snapshot changed")
        paths.append(str(path))
    db.execute(
        """create temp table raw_tm as select *,sha256(sequence) parent_hash,
        sha256(sequence[:position-1]||mut_residue||sequence[position+1:]) child_hash
        from read_parquet(?)""",
        [paths],
    )
    if db.execute("""select count(*) from raw_tm where sequence is not null and
            (sequence[position]!=wt_residue or mutation!=wt_residue||position||mut_residue
            or position not between 1 and length(sequence))""").fetchone()[0]:
        raise ValueError("Inconsistent reference numbering")
    db.execute("""create table thermal as
        select parent_hash,child_hash,cluster_id,split,pmid,doi,source_dataset,ph,dtm,
        buffer_norm,method_norm,measure_norm,wt_residue,mut_residue,position,
        case when sequence is null then 'missing_sequence'
        when ph is null then 'missing_ph'
        when pmid in (select pmid from raw_tm group by pmid having count(distinct split)>1)
         or doi in (select doi from raw_tm group by doi having count(distinct split)>1)
        then 'source_overlap' else 'eligible' end status
        from raw_tm""")
    db.execute(
        "create table thermal_origin as select ? revision, ? checksums", [REV, json.dumps(HASHES)]
    )
    for key in ["cluster_id", "parent_hash", "child_hash", "pmid", "doi"]:
        if db.execute(f"""select count(*) from (select {key} from thermal where
            status='eligible' and {key} is not null group by 1 having count(distinct split)>1)
            """).fetchone()[0]:
            raise ValueError(f"Overlap in {key}")
    if db.execute("""select count(*) from thermal a join thermal b on a.child_hash=b.parent_hash
            where a.status='eligible' and b.status='eligible' and a.split<>b.split""").fetchone()[
        0
    ]:
        raise ValueError("Cross-split child-parent match")
    if github:
        if digest(github) != "285ab904d18dc73a386a7dbe9b96e1f4752529f53a2e73f9ded528f482cb4c49":
            raise ValueError("S4346 snapshot changed")
        db.execute(
            """create table s4346_review as select name,sha256(wt_seq) parent_hash,
             sha256(mut_seq) child_hash,ph,dtm,
             exists(select 1 from thermal t where t.parent_hash=sha256(g.wt_seq)
             and t.child_hash=sha256(g.mut_seq) and t.ph=g.ph) exact_pair_ph
             from read_csv_auto(?) g""",
            [str(github)],
        )


def feature(a, b, ph, mode):
    base = (
        [(ph - 7) / 3, ((ph - 7) / 3) ** 2] + [int(a == x) for x in AA] + [int(b == x) for x in AA]
    )
    if mode == "constant":
        return [1.0]
    if mode == "identity":
        return base
    delta = charge(b, ph) - charge(a, ph)
    hyd = HYDRO[b] - HYDRO[a]
    return base + [delta, abs(delta), hyd / 5, abs(hyd) / 5]


def evaluate(db):
    # Collapse repeats only within the same source and recorded assay context.
    data = db.execute(
        """select split,cluster_id,parent_hash,wt_residue,mut_residue,ph,
        median(dtm) from thermal where status='eligible'
        group by split,cluster_id,parent_hash,wt_residue,mut_residue,ph,child_hash,
                 pmid,doi,method_norm,measure_norm,buffer_norm
        order by 1,2,3,4,5,6,7"""
    ).fetchall()
    split, clusters, parents, _, _, _, y = map(np.array, zip(*data, strict=True))
    train_clusters = np.unique(clusters[split == "train"])
    y = y.astype(float)
    test = split == "test"

    def weights(ids):
        _, inverse, n = np.unique(ids, return_inverse=True, return_counts=True)
        return 1 / n[inverse] / len(n)

    wtest = weights(clusters[test])
    result = []
    for mode in ("constant", "identity", "rules"):
        x = np.array([feature(a, b, p, mode) for _, _, _, a, b, p, _ in data])
        for fraction in (0.1, 0.25, 0.5, 1.0):
            scores = []
            k = round(len(train_clusters) * fraction)
            for seed in range(10 if fraction < 1 else 1):
                sample = np.random.default_rng(seed).permutation(train_clusters)[:k]
                mask = np.isin(clusters, sample)
                w = weights(clusters[mask])
                mx = w @ x[mask]
                my = w @ y[mask]
                z = x[mask] - mx
                beta = np.linalg.solve(
                    (z.T * w) @ z + 0.01 * np.eye(x.shape[1]), (z.T * w) @ (y[mask] - my)
                )
                scores.append(float(wtest @ abs((x[test] - mx) @ beta + my - y[test])))
            result.append(
                dict(
                    mode=mode, clusters=k, mae=float(np.mean(scores)), seed_sd=float(np.std(scores))
                )
            )
    return dict(
        observations=len(data),
        parents=len(set(parents)),
        test_clusters=len(set(clusters[test])),
        results=result,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("db", type=Path)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--github", type=Path)
    args = cli.parse_args()
    with duckdb.connect(str(args.db)) as db:
        db.execute("begin")
        load(db, args.folder, args.github)
        print(json.dumps(evaluate(db), indent=2))
        db.execute("commit")
