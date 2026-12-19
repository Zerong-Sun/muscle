"""Versioned aggregate affinity-ligand evidence ledger. No candidate or site exports."""

# HTML, CSS and canonical links are kept in their native layout.
# ruff: noqa: E501
import csv
import json
import math
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

import duckdb
from verify_dataset import verify

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "outputs/alkaliprotein"
DATE = "2026-12-14"
DEST = BASE / f"ligand-evidence-{DATE}"
PUBLIC = ROOT / "evaluations" / DATE
SNAPS = {
    "release-v0.6.2": "908d2a1816761c47d1cbb30ac9e61c308cfd961b212ff63ef470f61e66923822",
    "local-v0.6.2-sequence-review": "36830793666f14d4a6944a8358705c23b077470a255436feae15801557059200",
}
FAMILIES = {
    "industrial_kappa": "industrial_kappa_affinity",
    "synthetic_ch1": "synthetic_tpr_ch1_affinity",
    "protein_a_reference": "industrial_protein_a_affinity",
}
LINKS = {
    "selectivity": "https://www.thermofisher.com/us/en/home/life-science/antibodies/antibody-purification-kits-reagents.html",
    "protein_l": "https://pubmed.ncbi.nlm.nih.gov/12773190/",
    "protein_g": "https://pubmed.ncbi.nlm.nih.gov/3131664/",
    "ch1_product": "https://assets.thermofisher.com/TFS-Assets/LSG/manuals/MAN0017350_CapSelCH1XLAffMtx_PI.pdf",
    "resin_degradation": "https://pubmed.ncbi.nlm.nih.gov/19539295/",
    "resin_fouling": "https://pubmed.ncbi.nlm.nih.gov/26175184/",
    "data": "https://huggingface.co/datasets/kongdee/alkaliprotein/tree/fcbab36a6a096b0be9cd9fb55bb3cc8b65c55a38",
}
PRIOR = "7ed495bda08182bcfabeca8b334037a14ced32d7011053786f546f5e7f65e373"
LEGACY = "06a3f20ddeac64ba28a6c05c7c533ad25ee26adeb1ec800475d9ed213a37e94c"
AUDIT = "5824b6f775475f12826dc327acbf2ba9161eb9e4322106ab6786543dc43b6ad0"
AGG = "0ed0268769f73bcee2ade9a689bd5d0a2a5c8250c5e3142b4f62a4ef366feb68"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def encoded(obj):
    return json.dumps(obj, sort_keys=True, indent=2, ensure_ascii=False, allow_nan=False) + "\n"


def pinned(path, code):
    require(digest(path) == code, "Changed input: " + path.name)
    return json.loads(path.read_text())


def direct(row):
    return row["evidence_role"] == "direct" and row["label_kind"] == "point"


def summarize(z, status):
    by_key = defaultdict(set)
    by_task = defaultdict(set)
    for r in z:
        by_key[r["construct_id"]].add(r["task_id"])
        by_task[r["task_id"]].add(r["study_id"])
    complete = [r for r in z if status[r["construct_id"]] == "verified_complete"]
    return {
        "observations": len(z),
        "constructs": len(by_key),
        "studies": len({r["study_id"] for r in z}),
        "direct_points": sum(map(direct, z)),
        "verified_complete_rows": len(complete),
        "verified_complete_direct_points": sum(map(direct, complete)),
        "reference_only_rows": sum(status[r["construct_id"]] == "reference_only" for r in z),
        "unknown_rows": sum(status[r["construct_id"]] == "unknown" for r in z),
        "other_than_evidence_only": sum(r["candidate_status"] != "evidence_only" for r in z),
        "constructs_linking_multiple_tasks": sum(len(v) > 1 for v in by_key.values()),
        "tasks_with_two_or_more_studies": sum(len(v) > 1 for v in by_task.values()),
        "linked_parent_rows": sum(bool(r["parent_id"]) for r in z),
        "largest_study_rows": max(Counter(r["study_id"] for r in z).values(), default=0),
        "duplicate_links": sum(bool(r["duplicate_of"]) for r in z),
    }


def capacity_checks(rows):
    """Keep reported and calculated fields separate. Evaluate rounding assumptions only."""
    rows = [r for r in rows if r["task_id"] == "column_dbc10"]
    counts = Counter()
    delta = []
    fail = Counter()
    for r in rows:
        m = json.loads(r["measurement_json"])
        origin = m["label_origin"]
        require(
            origin in ("published_retention", "ratio_of_published_rounded_capacities"), "origin"
        )
        reported = origin == "published_retention"
        counts["reported" if reported else "derived"] += 1
        if not r["post"] or not r["pre"]:
            require(reported, "missing inputs to a derived ratio")
            continue
        a, b, x = (float(r[k]) for k in ("pre", "post", "value"))
        require(
            a > 0.5 and b > 0.5 and r["label_kind"] == "point" and r["unit"] == "percent",
            "pre/post",
        )
        ratio = 100 * b / a
        if not reported:
            require(abs(ratio - x) < 1e-7, "derived ratio changed")
            counts["derived_verified"] += 1
            continue
        require(x.is_integer() and m["reported_value"] == x, "unexpected report precision")
        counts["reported_with_pair"] += 1
        delta.append(abs(x - ratio))
        for step in (0, 0.05, 0.1, 0.5):
            lo = 100 * (b - step) / (a + step)
            hi = 100 * (b + step) / (a - step)
            fail[str(step)] += int(lo > x + 0.5 + 1e-10 or hi < x - 0.5 - 1e-10)
    return dict(counts) | {
        "rows": len(rows),
        "reported_without_pair": counts["reported"] - len(delta),
        "median_abs_difference_pp": median(delta),
        "max_abs_difference_pp": max(delta),
        "outside_assumed_rounding_envelope": dict(fail),
        "assumption": "Half width of each capacity in its own units. Integer reported retention +/-0.5 pp. No values overwritten.",
    }


def ch1_panel(rows, old):
    bli = [r for r in rows if r["task_id"] == "bli_binding_response"]
    y = [float(r["value"]) for r in bli]
    require(
        len(y) == 16 and all(direct(r) and r["unit"] == "percent" for r in bli), "unexpected BLI"
    )
    pairs = sum(x != z for x, z in combinations(y, 2))

    def panel(scene):
        return old["binding"]["scenarios"][scene]["panels"][FAMILIES["synthetic_ch1"]]

    observed = panel("as_recorded")
    assumed = panel("nominal_ph_sensitivity")
    require(observed["rows"] == len(y) and observed["complete"] == 0, "prior coverage")
    methods = {}
    for key in ("max", "equal", "simple_count"):
        item = assumed["methods"][key]
        require(
            item["total"] == pairs and item["wrong"] + item["correct"] + item["tied"] == pairs,
            "historical pair count",
        )
        v = (item["correct"] + 0.5 * item["tied"]) / pairs
        require(math.isclose(v, item["half_credit"]), "historical ties")
        methods[key] = v
    return {
        "bli_rows": len(y),
        "median_pct": median(y),
        "range_pct": [min(y), max(y)],
        "unequal_pairs": pairs,
        "outcome_ties": math.comb(len(y), 2) - pairs,
        "complete_four_scores_as_recorded": observed["complete"],
        "nominal_ph_only_concordance": methods,
        "scope": "One synthetic TPR panel only.",
    }


def load_snapshot(folder, old):
    path = BASE / folder
    pinned(path / "manifest.json", SNAPS[folder])
    data = verify(path)
    status = {r["construct_id"]: r["sequence_status"] for r in data["constructs"]}
    all_rows = data["observations"]
    members = {key: [r for r in all_rows if r["family_id"] == fam] for key, fam in FAMILIES.items()}
    selected = [r for z in members.values() for r in z]
    by_family = {k: summarize(z, status) for k, z in members.items()}
    profiles = []
    for family, z in members.items():
        for task in sorted({r["task_id"] for r in z}):
            cohort = [r for r in z if r["task_id"] == task]
            stats = summarize(cohort, status)
            profiles.append(
                dict(
                    family=family,
                    task=task,
                    **{
                        k: stats[k]
                        for k in (
                            "observations",
                            "constructs",
                            "studies",
                            "direct_points",
                            "verified_complete_direct_points",
                        )
                    },
                    pre_and_post=sum(bool(r["pre"] and r["post"]) for r in cohort),
                    protocols=len({r["readout_id"] for r in cohort}),
                    right_censored=sum(r["label_kind"] == "right_censored" for r in cohort),
                    qualitative=sum(r["label_kind"] == "qualitative" for r in cohort),
                    conflicts=sum(r["evidence_role"] == "conflict" for r in cohort),
                )
            )
    by_family["all_selected"] = summarize(selected, status)
    info = {
        "manifest_sha256": SNAPS[folder],
        "snapshot_rows": len(all_rows),
        "families": by_family,
        "tasks": profiles,
        "ch1": ch1_panel(members["synthetic_ch1"], old),
        "kappa_capacity_audit": capacity_checks(members["industrial_kappa"]),
        "dedicated_protein_g_family_rows": sum(
            "protein_g" in r["family_id"].lower() for r in all_rows
        ),
    }
    keys = (
        "family_id",
        "study_id",
        "task_id",
        "evidence_role",
        "unit",
        "label_kind",
        "value",
        "lower",
        "upper",
        "denominator",
        "candidate_status",
        "pre",
        "post",
    )
    ids = {
        r["observation_id"]: tuple(r[k] for k in keys) + (status[r["construct_id"]],)
        for r in selected
    }
    require(len(ids) == len(selected), "duplicate observation key")
    return info, ids


def order_reference(edges):
    nodes = sorted({item for edge in edges for item in edge})
    require(
        2 <= len(nodes) <= 7 and len(set(edges)) == len(edges) and all(a != b for a, b in edges),
        "not a small simple comparison set",
    )
    hist = [0] * (len(edges) + 1)
    for perm in permutations(nodes):
        pos = {key: index for index, key in enumerate(perm)}
        hist[sum(pos[a] < pos[b] for a, b in edges)] += 1
    return {
        "objects": len(nodes),
        "comparisons": len(edges),
        "edge_pairs": math.comb(len(edges), 2),
        "overlap_edge_pairs": sum(bool(set(i) & set(j)) for i, j in combinations(edges, 2)),
        "agreement_histogram": hist,
        "orders": sum(hist),
        "all_agree_share": hist[-1] / sum(hist),
    }


def historical():
    archive = pinned(BASE / "affinity-ligands/summary.json", LEGACY)
    prior = pinned(BASE / "review-2026-12-13/evidence.json", AUDIT)
    agg = pinned(BASE / "aggregation-review-2026-12-13/review.json", AGG)
    g = archive["protein_g"]
    ref = order_reference([(p["more_durable"], p["less_durable"]) for p in g["pairs"]])
    require(
        ref["comparisons"] == g["total"] == 4
        and sum(p["correct"] for p in g["pairs"]) == g["correct"] == 4,
        "direction flags",
    )
    ref["historical_direction_flags"] = g["correct"]
    legacy_l = archive["protein_l"]
    blocks = defaultdict(list)
    for r in legacy_l["rows"]:
        blocks[r["domain"]].append(float(r["capacity"]))
    pair_counts = [sum(i != j for i, j in combinations(v, 2)) for v in blocks.values()]
    p = prior["protein_l"]
    require(len(legacy_l["rows"]) == p["rows"] and len(blocks) == p["domains"], "domain identity")
    metrics = {}
    for name in ("M1_mean", "count"):
        row = p["metrics"][name]
        total = row["all"]
        require(
            sum(pair_counts) == total["total"] and max(pair_counts) == row["largest_domain_pairs"],
            "domain pairs",
        )
        require(
            math.isclose(
                (total["correct"] + 0.5 * total["tied"]) / total["total"], total["half_credit"]
            ),
            "half credit",
        )
        metrics[name] = [
            total["half_credit"],
            row["domain_macro_half_credit"],
            row["without_largest"]["half_credit"],
        ]
    ch = agg["ch1_folds"]
    return {
        "archive_digests": [LEGACY, AUDIT, AGG],
        "protein_l": dict(
            rows=p["rows"],
            domains=len(blocks),
            pairs=sum(pair_counts),
            max_domain_rows=max(map(len, blocks.values())),
            max_domain_pairs=max(pair_counts),
            share_largest=max(pair_counts) / sum(pair_counts),
            concordance=metrics,
            order=["all_pairs", "domain_macro", "without_largest"],
        ),
        "protein_g": ref,
        "ch1_same_fold": {
            "pairs": ch["within_fold_pairs"],
            "folds": ch["folds"],
            "cross_fold_excluded": ch["cross_fold_pairs_excluded"],
            "concordance": {
                k: ch["methods"][k]["half_credit"]
                for k in ("simple_count", "chemistry_ridge", "equal")
            },
        },
        "protein_a": {
            "reported_flags": prior["protein_a"]["direction_flags"],
            "printed_strict": prior["protein_a"]["strict_from_printed_scores"],
            "pairs": prior["protein_a"]["direction_pairs"],
        },
        "scope": "Historical aggregates only. Order reference conditions on a fixed comparison graph. No blind labels.",
    }


def compute():
    old = pinned(ROOT / "evaluations/2026-12-13/summary.json", PRIOR)
    public, p = load_snapshot("release-v0.6.2", old)
    local, q = load_snapshot("local-v0.6.2-sequence-review", old)
    require(
        p.keys() <= q.keys() and all(q[k] == v for k, v in p.items()), "incompatible shared rows"
    )
    delta = Counter(q[k][0] for k in q.keys() - p.keys())
    require(delta == {FAMILIES["protein_a_reference"]: 30}, "unexpected difference")
    for d in (local, public):
        stats = d["families"]["all_selected"]
        require(
            stats["direct_points"] == 337
            and stats["verified_complete_direct_points"] == 0
            and stats["constructs_linking_multiple_tasks"] == 0
            and d["dedicated_protein_g_family_rows"] == 0,
            "changed population",
        )
    return {
        "schema": "alkaliprotein.ligand-evidence.v1",
        "date": DATE,
        "scope": "Retrospective aggregate. Industrial kappa is a proxy category only. CH1 denotes the target.",
        "data": public,
        "prior_public_aggregate_sha256": PRIOR,
        "sources": LINKS,
    }, {
        "local": local,
        "old": historical(),
        "same_observations": len(p),
        "additional_local": len(q) - len(p),
    }


def tables(public, private):
    info = {"public": public["data"], "local": private["local"]}
    records = {
        "families": [
            dict(snapshot=s, family=k, **v)
            for s, d in info.items()
            for k, v in d["families"].items()
        ],
        "endpoints": [dict(snapshot=s, **row) for s, d in info.items() for row in d["tasks"]],
        "references_list": [dict(topic=k, link=v) for k, v in LINKS.items()],
        "evidence_limits": [
            dict(
                subject="Protein L",
                evidence="within-domain historical",
                limitation="unlinked industrial kappa records",
            ),
            dict(
                subject="Protein G",
                evidence="four ordinal relationships",
                limitation="shared objects and one source",
            ),
            dict(
                subject="CH1",
                evidence="synthetic TPR BLI",
                limitation="reference only and different scaffold from commercial product",
            ),
            dict(
                subject="Protein A",
                evidence="historical control",
                limitation="prior answers visible and no verified chain linkage",
            ),
        ],
        "ordering_null": [
            dict(matches=i, order_count=n)
            for i, n in enumerate(private["old"]["protein_g"]["agreement_histogram"])
        ],
        "reports": [
            dict(section="public", body=encoded(public)),
            dict(section="internal_supplement", body=encoded(private)),
        ],
    }
    for row in records["evidence_limits"]:
        row["interface_attribution"] = "undetermined"
    return records


def database(folder, records):
    counts = {}
    for engine in ("sqlite", "duckdb"):
        path = folder / ("ligands." + engine)
        connect = sqlite3.connect if engine == "sqlite" else duckdb.connect
        with closing(connect(str(path))) as con:
            for key, rows in records.items():
                columns = list(rows[0])
                defs = ", ".join(
                    col + (" INTEGER" if isinstance(rows[0][col], int) else " TEXT") + " NOT NULL"
                    for col in columns
                )
                con.execute(f"create table {key} ({defs})")
                vals = [tuple(row[k] for k in columns) for row in rows]
                con.executemany(
                    f"insert into {key} values ({','.join('?' for c in columns)})", vals
                )
            con.execute("create unique index cohort_id on families(snapshot,family)")
            con.execute("create unique index task_id on endpoints(snapshot,family,task)")
            con.commit()
        conn = (
            sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
            if engine == "sqlite"
            else duckdb.connect(str(path), read_only=True)
        )
        with closing(conn) as con:
            if engine == "sqlite":
                require(
                    con.execute("pragma integrity_check").fetchone() == ("ok",), "sqlite integrity"
                )
            for key, rows in records.items():
                fetched = con.execute(f"select * from {key}").fetchall()
                require(
                    sorted(fetched) == sorted(tuple(row[k] for k in rows[0]) for row in rows),
                    "wrong DB data " + key,
                )
                counts[key] = len(rows)
            require(
                sorted(
                    con.execute("""select snapshot,sum(observations),sum(direct_points),
                 sum(verified_complete_direct_points) from endpoints group by snapshot""").fetchall()
                )
                == [("local", 483, 337, 0), ("public", 453, 337, 0)],
                "wrong DB endpoints",
            )
    return counts


def render(folder):
    from markdown_it import MarkdownIt

    paper = ROOT / "prd/alkali" / f"ligand_evidence_{DATE}.md"
    page = MarkdownIt("commonmark").enable("table").render(paper.read_text())
    page = page.replace("<table>", '<div class="scroller" tabindex="0"><table>').replace(
        "</table>", "</table></div>"
    )
    require(page.count("<h2>") == 8, "Unexpected report outline")
    for i in range(8):
        page = page.replace("<h2>", f'<h2 id="part{i}">', 1)
    css = """
    *{box-sizing:border-box}body{margin:0;background:#f6f5ef;color:#183438;font:16px/1.87 system-ui,'PingFang SC',sans-serif;
    font-variant-numeric:tabular-nums}main{width:92%;max-width:1020px;margin:auto;padding:16px 0 62px}
    nav,footer{display:flex;flex-wrap:wrap;gap:5px 23px;font-size:14px;padding:10px 0;border-bottom:1px solid #bbcfc7}
    a{color:#006956;text-underline-offset:4px}a:hover{color:#ae4526}nav strong{margin-right:auto}
    h1{font-size:clamp(27px,4.6vw,41px);letter-spacing:-.02em;line-height:1.28;margin:38px 0 12px}
    h1+p{color:#536967;margin:0 0 25px;font-size:14px}h2{font-size:24px;margin:35px 0 12px;border-top:1px solid #bfccc4;padding-top:23px}
    .highlights{display:grid;grid-template-columns:repeat(3,1fr);gap:1px;background:#547774;border-radius:12px;overflow:hidden}
    .highlights div{background:#103f3e;color:#fafefa;padding:19px 23px;font-size:15px}
    b{display:block;color:#bcf1d4;font-size:33px;line-height:1.5}
    .scroller{max-width:100%;overflow-x:auto;margin:18px 0}table{width:100%;border-collapse:collapse;font-size:15px}
    th,td{padding:10px 14px;text-align:left;min-width:73px;border-bottom:1px solid #dce3e0;line-height:1.6}
    th{background:#dcebe5}td{background:white}tr>:first-child{min-width:130px}strong{color:#125d51}
    footer{margin-top:34px;border-top:1px solid #bfccc4}
    @media(max-width:650px){body{font-size:15px}nav strong{width:100%}.highlights{grid-template-columns:1fr}
    .highlights div{padding:10px 14px}b{display:inline-block;font-size:23px;margin-right:12px;min-width:90px}
    h2{font-size:21px}th,td{padding:8px 10px;font-size:14px}}
    @media print{body{font-size:11pt;background:white}nav,footer{display:none}h2{break-after:avoid}
    tr,.highlights{break-inside:avoid}.highlights{print-color-adjust:exact}.scroller{overflow:visible}
    td,th,tr>:first-child{min-width:0;font-size:10pt;padding:6px}main{width:99%}}
    """
    cards = """<section class="highlights"><div><b>345/395</b>Protein L 单域贡献的样品对</div>
    <div><b>5 个</b>Protein G 四对比较涉及的对象</div>
    <div><b>0/16</b>合成 CH1 结合点值中有完整受测链</div></section>"""
    page = page.replace('<h2 id="part0">', cards + '<h2 id="part0">')
    src = (
        """<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
    <meta name="viewport" content="width=device-width,initial-scale=1">
    <title>三类亲和配基的耐碱证据 · AlkaliProtein</title><style>"""
        + css
        + """</style></head>
    <body id="top"><main><nav><strong>AlkaliProtein　/　亲和配基</strong>
    <a href="#part1">结合解释</a><a href="#part2">Protein L</a><a href="#part3">Protein G</a>
    <a href="#part4">CH1</a><a href="#part5">Protein A</a><a href="#part6">核验</a></nav>"""
        + page
        + """
    <footer><a href="families.csv">材料统计</a><a href="endpoints.csv">端点表</a>
    <a href="ligands.sqlite">SQLite</a><a href="ligands.duckdb">DuckDB</a>
    <a href="validation.json">校验信息</a><a href="#top">返回顶部</a></footer></main></body></html>"""
    )
    (folder / "report.html").write_text(src)
    (folder / "report.md").write_bytes(paper.read_bytes())


def build():
    a, b = compute()
    require(PUBLIC.joinpath("README.md").is_file(), "missing public review")
    records = tables(a, b)
    DEST.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=DEST) as tmp:
        tmp = Path(tmp)
        (tmp / "internal.json").write_text(encoded(b))
        (tmp / "public.json").write_text(encoded(a))
        for table, rows in records.items():
            if table != "reports":
                with (tmp / (table + ".csv")).open("w", newline="") as stream:
                    writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                    writer.writeheader()
                    writer.writerows(rows)
        n = database(tmp, records)
        render(tmp)
        checks = {
            "database_readback": ["SQLite", "DuckDB"],
            "tables": n,
            "same_public_local_keys_and_fields": b["same_observations"],
            "script_sha256": digest(Path(__file__)),
            "files": {f.name: digest(f) for f in sorted(tmp.iterdir())},
        }
        (tmp / "validation.json").write_text(encoded(checks))
        for p in tmp.iterdir():
            p.replace(DEST / p.name)
    (PUBLIC / "summary.json").write_text(encoded(a))
    (PUBLIC / "SHA256SUMS").write_text(
        "".join(digest(PUBLIC / k) + "  " + k + "\n" for k in ("README.md", "summary.json"))
    )
    return n


if __name__ == "__main__":
    print(build())
