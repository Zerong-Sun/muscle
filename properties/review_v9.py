"""Build a checked v0.9 copy, retain the v0.8 database and quarantine flags."""

import argparse
import csv
import hashlib
import json
import os
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb

from . import review_v8
from .literature import digest

ROOT = Path("outputs/properties/v9")
LOCAL = ROOT / "local"
REPORT = Path("evaluations/2026-12-19/v9")
SOURCE = Path("properties/sources")
BASE = review_v8.LOCAL / "properties.duckdb"
PARENT = "d4e2d0451a2c29be4217f054d0ac2cdac8be3cf510160f802dcf934007cb70eb"
QUEUE = REPORT / "followup.csv"
GROUPS = ("enz", "form", "external")
SOURCES = (*GROUPS, "comparison", "selection")
DATA = {g + "_" + p.stem: p for g in SOURCES for p in sorted((SOURCE / f"v9_{g}").glob("*.csv"))}
DATA.update(
    {
        p: REPORT / f"{p}.csv"
        for p in [
            "cases",
            "excluded",
            "predictions",
            "scores",
            "by_paper",
            "sensitivity",
            "repeated",
            "phases",
            "overlap",
            "pairing",
        ]
    }
)
FIGURES = ["form_figures"]


def pins():
    if review_v8.release(check=True)["fingerprint"] != PARENT:
        raise ValueError("v0.8 source changed")
    paths = [
        BASE,
        Path("properties/review_v9.py"),
        *DATA.values(),
        REPORT / "protocol.md",
        Path("evaluations/2026-12-18/v8/frozen.json"),
        Path("evaluations/2026-12-18/v8/by_paper.csv"),
        REPORT / "ph/coverage.json",
        REPORT / "ph/coverage.py",
        SOURCE / "v9_external/candidates.txt",
        REPORT / "validate.py",
    ]
    for g in SOURCES:
        paths.extend(sorted((SOURCE / f"v9_{g}").glob("*.py")))
    paths.extend(
        SOURCE / f"v6_literature/{n}.py" for n in ["acquire", "catalogue", "screen", "search"]
    )
    for name in FIGURES + ["external_documents"]:
        with DATA[name].open() as fp:
            for r in csv.DictReader(fp):
                f = Path(r["local_file"]).resolve().relative_to(Path.cwd())
                if not f.is_relative_to(ROOT) or digest(f) != r["sha256"]:
                    raise ValueError((name, f))
                paths.append(f)
    return {str(p): digest(p) for p in paths}


def build(db):
    for name, path in DATA.items():
        db.execute(
            f"""CREATE TABLE v9_{name} AS SELECT * FROM
        read_csv(?,header=true,delim=',',all_varchar=true,strict_mode=true,sample_size=-1)""",
            [str(path)],
        )
    review = " UNION ALL ".join(f"SELECT '{g}' AS section,* FROM v9_{g}_review" for g in GROUPS)
    db.execute("CREATE TABLE v9_review AS " + review)
    db.execute(
        "CREATE VIEW v9_figures AS SELECT * FROM v8_figures UNION ALL "
        + " UNION ALL ".join(f"SELECT pmcid,sha256,local_file,url FROM v9_{f}" for f in FIGURES)
    )
    db.execute("""
    CREATE UNIQUE INDEX v9_unique_review ON v9_review(pmcid);
    CREATE UNIQUE INDEX v9_unique_case ON v9_cases(pmcid,block,series);
    CREATE UNIQUE INDEX v9_unique_pred ON v9_predictions(pmcid,block,series,model);
    CREATE UNIQUE INDEX v9_unique_score ON v9_scores(task,model);
    CREATE VIEW v9_catalog AS
      WITH universe AS (
        SELECT * EXCLUDE(previous_status) FROM v8_catalog
        UNION ALL BY NAME SELECT *,'v9' AS batch FROM v9_external_papers)
      SELECT p.* EXCLUDE(review_status,section,locator,evidence_zh,gap_zh),
        p.review_status AS previous_status,
        case when r.decision is null and p.review_status='extracted' then 'extracted8'
        else coalesce(r.decision,p.review_status) end AS review_status,
        coalesce(r.section,p.section) AS section,coalesce(r.locator,p.locator) AS locator,
        coalesce(r.evidence_zh,p.evidence_zh) AS evidence_zh,coalesce(r.gap_zh,p.gap_zh) AS gap_zh
      FROM universe p LEFT JOIN v9_review r USING(pmcid);
    CREATE VIEW v9_documents AS SELECT * FROM v8_documents UNION ALL BY NAME
        SELECT * FROM v9_external_documents;
    CREATE VIEW v9_followup AS
      SELECT pmcid,doi,topic_zh,review_status,title,locator,evidence_zh,gap_zh,url,n_supplements
      FROM v9_catalog WHERE review_status='conflict';
    CREATE VIEW v9_thermal_pairs AS
      SELECT a.pmcid,a.panel AS block,a.material AS series,
         a.tm_c::double-b.tm_c::double AS x, ln(a.half_min::double/b.half_min::double) AS y
      FROM v9_external_thermal a JOIN v9_external_thermal b
        USING(pmcid,panel,temperature_c,tm_method)
      WHERE a.reference='0' AND b.reference='1' AND a.status='primary' AND b.status='primary';
    CREATE VIEW v9_pressure_reported AS
      SELECT * FROM v9_form_pressure WHERE quality='reported';
    CREATE VIEW v9_recalculated AS
     WITH blocks AS (
        SELECT 'thermal' AS task,model,pmcid,block,
         avg(abs(predicted::double-observed::double)) AS error
        FROM v9_predictions GROUP BY ALL),
     papers AS (SELECT task,model,pmcid,avg(error) AS mae FROM blocks GROUP BY ALL)
     SELECT task,model,count(*) AS papers,avg(mae) AS mae FROM papers GROUP BY ALL;
    """)


def verify(db):
    checks = [
        (263, "select count(*) from v9_catalog"),
        (66, "select count(*) from v9_review"),
        (212, "select count(*) from v9_catalog where n_supplements::int>0"),
        (4, "select count(*) from v9_followup"),
        (4, "select count(*) from v9_catalog where review_status='reserved'"),
        (
            0,
            """select count(*) from (select * from v9_review where section!='external') a
            full join v8_followup b using(pmcid) where a.pmcid is null or b.pmcid is null""",
        ),
        (
            0,
            """select count(*) from (select * from v9_review where section='external') a
            full join v9_external_papers b using(pmcid) where a.pmcid is null or b.pmcid is null""",
        ),
        (
            0,
            """select count(*) from v9_review where nullif(trim(locator),'') is null
            or nullif(trim(evidence_zh),'') is null or nullif(trim(gap_zh),'') is null""",
        ),
        (
            0,
            """select count(*) from v9_external_papers where open_access is distinct from 'True'
            or retracted is distinct from 'False' or article_type!='research-article'""",
        ),
        (
            0,
            """select count(*) from v9_catalog p full join
          (select pmcid,count(*) filter(where kind='article') n,
          count(*) filter(where kind='supplement') s from v9_documents group by 1) d using(pmcid)
          where n is distinct from 1 or s is distinct from n_supplements::int""",
        ),
        (643, "select count(distinct sha256) from v9_documents"),
        (94, "select count(distinct sha256) from v9_figures"),
        (13, "select count(*) from v9_catalog where review_status='extracted'"),
        (34, "select count(*) from v9_catalog where review_status='extracted8'"),
        (11, "select count(*) from v9_catalog where review_status='external_main'"),
        (1, "select count(*) from v9_external_quarantine"),
        (
            0,
            """select count(*) from v9_external_quarantine q join v9_documents d
            using(pmcid,filename)""",
        ),
        (
            0,
            """select count(*) from v9_external_formats f full join
            (select * from v9_external_documents where kind='supplement') d
            using(pmcid,sha256,filename) where d.pmcid is null or f.pmcid is null""",
        ),
        (1, "select count(*) from v9_external_formats where status='review'"),
        (
            0,
            """select count(*) from (select pmcid from v9_figures
             union select pmcid from v9_review) s
          left join v9_catalog c using(pmcid) where c.partition is distinct from 'open'""",
        ),
        (0, "select count(*) from v9_cases join v8_cases using(pmcid)"),
        (0, "select count(*) from v9_cases join v7_predictions using(pmcid)"),
        (54, "select count(*) from v9_thermal_pairs"),
        (11, "select count(distinct pmcid) from v9_thermal_pairs"),
        (
            0,
            """select count(*) from v9_thermal_pairs a full join v9_cases b
            using(pmcid,block,series) where a.pmcid is null or b.pmcid is null
            or b.status!='primary' or abs(a.x-b.x::double)>1e-8 or abs(a.y-b.y::double)>1e-8""",
        ),
        (
            0,
            """select count(*) from v9_cases c join v9_catalog p using(pmcid)
            where review_status!='external_main'""",
        ),
        (0, """select count(*) from v9_cases join v9_excluded using(pmcid,block,series)"""),
        (35, "select count(*) from v9_excluded"),
        (
            0,
            """select count(*) from v9_cases c full join
        (select pmcid,block,series,count(*) n from v9_predictions group by all) p
        using(pmcid,block,series) where c.pmcid is null or n is distinct from 5""",
        ),
        (
            0,
            """select count(*) from v9_predictions p join v9_cases c using(pmcid,block,series)
       where p.observed::double is distinct from c.y::double or predicted is null
       or observed is null or error is null or not isfinite(error::double)
       or not isfinite(predicted::double) or not isfinite(observed::double)
       or abs(error::double-abs(predicted::double-observed::double))>1e-8""",
        ),
        (
            0,
            """select count(*) from (select * from v9_scores where task='thermal') s
       full join v9_recalculated r using(task,model) where s.model is null or r.model is null
       or s.papers::int is distinct from r.papers or s.error is null
       or not isfinite(s.error::double) or abs(s.error::double-r.mae)>1e-9""",
        ),
        (8, "select count(*) from v9_cases where y::double<0"),
        (3, "select count(*) from v9_cases where ratio::double between 0.9 and 1.1"),
        (296, "select count(*) from v9_pressure_reported"),
        (40, "select count(*) from v9_enz_graph_points where quality='graph_estimate'"),
        (12, "select count(*) from v9_form_paired where quality='digitized'"),
        (58, "select count(*) from v9_comparison_metrics"),
    ]
    checks.extend(
        (263, f"select count(distinct lower({k})) from v9_catalog")
        for k in ("title", "pmid", "pmcid", "doi")
    )
    for n, sql in checks:
        actual = db.execute(sql).fetchone()[0]
        if actual != n:
            raise ValueError((sql, n, actual))
    return {
        t: db.execute(f"select count(*) from {t}").fetchone()[0]
        for (t,) in db.sql(
            "select table_name from information_schema.tables "
            "where starts_with(table_name,'v9_') order by 1"
        ).fetchall()
    }


def release(check=False):
    manifest = pins()
    key = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()
    target = LOCAL / "properties.duckdb"
    meta = LOCAL / "release.json"
    LOCAL.mkdir(exist_ok=True, parents=True)
    if target.exists():
        prev = json.loads(meta.read_text())
        if digest(target) != prev["database_sha256"]:
            raise ValueError("Changed local v9 database")
        if prev["fingerprint"] == key and QUEUE.exists() and digest(QUEUE) == prev["queue_sha256"]:
            with duckdb.connect(str(target), read_only=True) as db:
                if verify(db) != prev["summary"]:
                    raise ValueError("v9 data drift")
            return prev
    if check:
        raise ValueError("Rebuild v9")
    with TemporaryDirectory(dir=LOCAL) as tmp:
        stage = Path(tmp) / target.name
        queue = Path(tmp) / QUEUE.name
        shutil.copyfile(BASE, stage)
        with duckdb.connect(str(stage)) as db:
            build(db)
            summary = verify(db)
            db.execute(
                "COPY (SELECT * FROM v9_followup ORDER BY review_status DESC,topic_zh,pmcid) TO ? "
                "(FORMAT CSV,HEADER true)",
                [str(queue)],
            )
        rec = dict(
            fingerprint=key,
            database_sha256=digest(stage),
            inputs=manifest,
            queue_sha256=digest(queue),
            summary=summary,
        )
        note = Path(tmp) / meta.name
        note.write_text(json.dumps(rec, indent=2) + "\n")
        if target.exists():
            hist = LOCAL / "history" / prev["database_sha256"]
            hist.mkdir(parents=True, exist_ok=True)
            for p in [target, meta, QUEUE]:
                if p.exists() and not (hist / p.name).exists():
                    shutil.copyfile(p, hist / p.name)
        for a, b in [(stage, target), (queue, QUEUE), (note, meta)]:
            os.replace(a, b)
    return rec


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    print(json.dumps(release(parser.parse_args().check)["summary"], indent=2))
