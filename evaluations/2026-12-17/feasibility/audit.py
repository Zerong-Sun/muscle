"""Read-only development audit of Muscle Properties v0.5. No stability labels are read."""

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import duckdb
import numpy as np


def panel_inventory(db, review=None):
    """One panel per study, protocol, parent and pH interval, regardless of its size."""
    scans = db.execute("""
        select distinct split, cluster_id, parent_hash, pmid, method_norm, measure_norm,
               buffer_norm, exp_temperature, child_hash, ph, wt_residue, mut_residue,
               position, buffer_conc_raw, ion_raw, ion_conc_raw, state
        from stability where endpoint='tm' and review_status='context_complete'
          and parent_hash <> child_hash and pmid is not null
          and lower(trim(buffer_norm)) not in ('','unknown')
          and lower(trim(method_norm)) not in ('','unknown')
          and lower(trim(measure_norm)) not in ('','unknown')
        order by all
    """).fetchall()
    result = {}
    for tier in ["category", "recorded_context", "buffer_concentration"]:
        groups = defaultdict(lambda: defaultdict(set))
        substitutions = {}
        for row in scans:
            child, ph, wt, mut, position, conc, *_ = row[8:]
            if tier == "buffer_concentration" and not conc:
                continue
            key = row[:8] if tier == "category" else row[:8] + row[13:]
            groups[key][child].add(ph)
            identity = wt, mut, position
            if substitutions.setdefault((key, child), identity) != identity:
                raise ValueError("Inconsistent substitution metadata")
        bins = defaultdict(dict)
        for key, variants in groups.items():
            for child, phs in variants.items():
                for lo, hi in combinations(sorted(phs), 2):
                    bins[key, lo, hi][child] = substitutions[key, child]
        panels = [
            (key, lo, hi, variants)
            for (key, lo, hi), variants in bins.items()
            if len(variants) >= 2
        ]
        for scope in ["all_ph", "across_7"]:
            selected = [p for p in panels if scope == "all_ph" or p[1] < 7 < p[2]]
            stats = {}
            for split in ["all", "train", "validation", "test"]:
                subset = [p for p in selected if split == "all" or p[0][0] == split]
                papers = Counter()
                identical = 0
                for key, _, _, variants in subset:
                    n = len(variants)
                    papers[key[3]] += n * (n - 1) // 2
                    identical += sum(
                        1
                        for a, b in combinations(variants.values(), 2)
                        if all(x is not None for x in a + b) and a[:2] == b[:2] and a[2] != b[2]
                    )
                stats[split] = dict(
                    panels=len(subset),
                    parents=len({p[0][2] for p in subset}),
                    clusters=len({p[0][1] for p in subset}),
                    papers=len(papers),
                    rectangles=sum(papers.values()),
                    same_substitution=identical,
                    top_papers=papers.most_common(3),
                )
                if review is not None and split == "all":
                    for pmid, n_rectangles in papers.items():
                        entry = review.setdefault(pmid, {"pmid": pmid})
                        entry[tier + "_" + scope] = n_rectangles
                        if tier == "category" and scope == "all_ph":
                            source = [p for p in subset if p[0][3] == pmid]
                            entry.update(
                                url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                                split=" ".join(sorted({p[0][0] for p in source})),
                                parents=len({p[0][2] for p in source}),
                                panels=len(source),
                            )
            result[tier + "_" + scope] = stats
    return result


def ridge(a, y, b):
    """Train-only scaling, unpenalized intercept, unit penalty on standardized features."""
    mu, sd = a.mean(0), a.std(0)
    keep = sd > 1e-9
    a, b = [(v[:, keep] - mu[keep]) / sd[keep] for v in (a, b)]
    bias = y.mean()
    if not a.shape[1]:
        return np.full(len(b), bias)
    w = np.linalg.solve(a.T @ a + np.eye(a.shape[1]), a.T @ (y - bias))
    return bias + b @ w


def transfer(x, y, blocks, train, test, *, self_control=False, rng=None):
    """Predict change in N30 from context. Never expose held-out N30 to either fit."""
    context = x[:, :7]
    auxiliary = (y if self_control else x[:, 7]).copy()
    if rng is not None:
        for group in sorted(set(blocks[train])):
            indices = train & (blocks == group)
            auxiliary[indices] = rng.permutation(auxiliary[indices])
    proxy = np.full(len(y), np.nan)
    for group in sorted(set(blocks[train])):
        fit = train & (blocks != group)
        val = train & (blocks == group)
        if not fit.any():
            raise ValueError("Cannot cross-fit chemistry with a single transition")
        proxy[val] = ridge(context[fit], auxiliary[fit], context[val])
    proxy[test] = ridge(context[train], auxiliary[train], context[test])
    return ridge(proxy[train, None], y[train], proxy[test, None])


def diagnostic(db):
    """Separate retrospective assay availability from pre-exposure prediction."""
    rows = db.execute("""
        select a.sample, b.sample, a.ph, b.ph, a.temperature_c, a.context_json,
               c.chemical_delta, c.physical_delta, c.functional_delta
        from triplet_changes c join triplets a on a.study_id=c.study_id
          and a.sample=c.reference_id join triplets b on b.study_id=c.study_id
          and b.sample=c.target_id where c.study_id='10.1016/j.ijbiomac.2026.152614'
          and c.comparison='ph' and not c.cross_design and a.ph<b.ph
          and a.temperature_c=b.temperature_c and a.context_json=b.context_json
          and a.duration_h=b.duration_h order by 3,4,1
    """).fetchall()
    if len(rows) != 32 or len({s for row in rows for s in row[:2]}) != 64:
        raise ValueError("Expected 32 non-overlapping within-design contrasts")
    blocks, design, features, y = [], [], [], []
    for _, _, lo, hi, temp, context, chem, sec, binding in rows:
        env = json.loads(context)
        blocks.append(f"{lo:g}->{hi:g}")
        design.append(env["design"])
        features.append(
            [
                lo,
                hi,
                temp,
                env["tbhp_pct"],
                env["glucose_m"],
                env["lux"],
                int(env["design"] == "harsh"),
                chem,
                sec,
                hi - lo,
                hi**2 - lo**2,
            ]
        )
        y.append(binding)
    x, y = np.asarray(features), np.asarray(y)
    metrics = {}
    for label, groups in [("ph", blocks), ("design", design)]:
        scores = {}
        for name, cols in [
            ("mean", []),
            ("delta_ph", [9]),
            ("delta_ph_quadratic", [9, 10]),
            ("context", list(range(7))),
            ("predicted_N30", []),
            ("predicted_binding_control", []),
            ("context+SEC", [*range(7), 8]),
            ("context+N30", list(range(8))),
            ("context+N30+SEC", list(range(9))),
            ("SEC", [8]),
            ("N30", [7]),
            ("N30+SEC", [7, 8]),
        ]:
            errors = {}
            for group in sorted(set(groups)):
                test = np.array(groups) == group
                train = ~test
                if name == "predicted_N30":
                    prediction = transfer(x, y, np.asarray(blocks), train, test)
                elif name == "predicted_binding_control":
                    prediction = transfer(x, y, np.asarray(blocks), train, test, self_control=True)
                else:
                    prediction = ridge(x[train][:, cols], y[train], x[test][:, cols])
                errors[group] = round(float(np.abs(y[test] - prediction).mean()), 6)
            scores[name] = dict(
                fold_mae_pp=errors, macro_mae_pp=round(np.mean(list(errors.values())), 5)
            )
        # Preserve each training transition's level distribution, remove run-level pairing.
        rng = np.random.default_rng(20261217)
        shuffled = []
        for _ in range(200):
            fold_errors = []
            for group in sorted(set(groups)):
                test = np.array(groups) == group
                pred = transfer(x, y, np.asarray(blocks), ~test, test, rng=rng)
                fold_errors.append(np.abs(y[test] - pred).mean())
            shuffled.append(np.mean(fold_errors))
        scores["shuffled_N30"] = dict(
            draws=len(shuffled),
            macro_mae_quantiles_05_50_95=np.quantile(shuffled, [0.05, 0.5, 0.95]).round(5).tolist(),
        )
        metrics[label] = scores
    return dict(
        blocks=Counter(blocks),
        designs=Counter(design),
        sign_pattern=int(((x[:, 7] > 0) & (x[:, 8] > 0) & (y < 0)).sum()),
        binding_change_pp=[min(y), max(y)],
        diagnostic_only=metrics,
    )


def export_queue(review, path):
    """Write a fresh review sheet, never overwrite completed annotations."""
    columns = ["pmid", "url", "split", "parents", "panels"]
    counts = [
        tier + "_" + scope
        for tier in ("category", "recorded_context", "buffer_concentration")
        for scope in ("all_ph", "across_7")
    ]
    annotations = [
        "protocol_locator",
        "construct_check",
        "buffer_and_salt",
        "scan_reversibility",
        "error_and_replicates",
        "source_overlap",
        "license",
        "decision",
        "reason",
        "reviewer",
    ]
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=columns + counts + annotations, lineterminator="\n"
        )
        writer.writeheader()
        for entry in sorted(
            review.values(),
            key=lambda e: (-e.get("category_across_7", 0), -e["category_all_ph"], e["pmid"]),
        ):
            writer.writerow({**dict.fromkeys(counts, 0), **entry, "decision": "pending"})


def audit(db, review=None):
    summary = {}
    for key, query in {
        "enzymes": """select task_id, count(*) n, count(distinct sequence) n_sequences,
          count(distinct group_id) groups_n, count(chemical_pct) chemical, count(monomer_pct) sec,
          count(pressure_mpa) pressure, count(md_contact_fraction) md
          from assays group by rollup(task_id) order by 1""",
        "index": """select count(*) n, count(distinct parent_hash) parents,
          count(distinct pmid) papers, count(*) filter(where lower(buffer_norm)='unknown') unknown_n
          from multi_ph""",
        "dtm": """with groups_by_ph as (
          select parent_hash, child_hash, cluster_id, pmid, method_norm, measure_norm, buffer_norm
          from thermal where status='eligible' and buffer_norm is not null group by all
          having count(distinct ph)>1)
          select scope, count(*) groups_n, count(distinct (parent_hash,child_hash)) pairs,
          count(distinct parent_hash) parents, count(distinct pmid) papers
          from groups_by_ph cross join (values ('non_null'),('named')) t(scope)
          where scope='non_null' or lower(trim(buffer_norm)) not in ('','unknown')
          group by scope order by 1""",
        "linkage": """select linkage, count(*) n, count(distinct material) material_names,
          count(distinct study_id) papers from triplets group by rollup(linkage) order by 1""",
        "pm": """select quality, count(*) n from analytical
          where endpoint='unfolding_midpoint_pressure' group by all order by 1""",
    }.items():
        result = db.execute(query)
        summary[key] = [
            dict(zip([v[0] for v in result.description], row, strict=True))
            for row in result.fetchall()
        ]
    return dict(coverage=summary, tm=panel_inventory(db, review), single_material=diagnostic(db))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("--queue", type=Path, help="New CSV file for source review")
    args = parser.parse_args()
    with args.database.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "sha256").hexdigest()
    review = {}
    with duckdb.connect(str(args.database), read_only=True) as db:
        result = audit(db, review)
    if args.queue:
        export_queue(review, args.queue)
    print(json.dumps(dict(database_sha256=checksum, **result), indent=2, allow_nan=False))
