"""Build a checked v0.8 copy, retain the v0.7 database and quarantine flags."""

import argparse
import csv
import hashlib
import json
import os
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb

from . import review_v7
from .literature import digest

ROOT = Path("outputs/properties/v8")
LOCAL = ROOT / "local"
REPORT = Path("evaluations/2026-12-18/v8")
SOURCE = Path("properties/sources")
BASE = review_v7.LOCAL / "properties.duckdb"
PARENT = "cc1c826eb2f1ff882d9bc71f68144519fbd8984df9865c5c9591c9590024f269"
QUEUE = REPORT / "followup.csv"
GROUPS = ("chem", "enz", "form", "external")
DATA = {g + "_" + p.stem: p for g in GROUPS for p in sorted((SOURCE / f"v8_{g}").glob("*.csv"))}
DATA.update(
    {
        x: REPORT / f"{x}.csv"
        for x in [
            "cases",
            "predictions",
            "scores",
            "by_paper",
            "sensitivity",
            "pairing",
            "graph_gain",
            "downward",
            "overlap",
        ]
    }
)
FIGURES = ["chem_figures", "form_figures", "enz_graphics", "external_figures"]


def pins():
    if review_v7.release(check=True)["fingerprint"] != PARENT:
        raise ValueError("v0.7 source changed")
    paths = [
        BASE,
        Path("properties/review_v8.py"),
        *DATA.values(),
        REPORT / "protocol.md",
        REPORT / "frozen.json",
        SOURCE / "v8_external/candidates.txt",
        *[REPORT / f"{p}.py" for p in ["freeze", "validate", "diagnostics", "overlap"]],
    ]
    for g in GROUPS:
        paths.extend(sorted((SOURCE / f"v8_{g}").glob("*.py")))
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
            f"""CREATE TABLE v8_{name} AS SELECT * FROM
        read_csv(?,header=true,delim=',',all_varchar=true,strict_mode=true,sample_size=-1)""",
            [str(path)],
        )
    review = " UNION ALL ".join(f"SELECT '{g}' AS section,* FROM v8_{g}_review" for g in GROUPS)
    db.execute("CREATE TABLE v8_review AS " + review)
    db.execute(
        "CREATE VIEW v8_figures AS "
        + " UNION ALL ".join(f"SELECT pmcid,sha256,local_file,url FROM v8_{f}" for f in FIGURES)
    )
    db.execute("""
    CREATE UNIQUE INDEX v8_unique_review ON v8_review(pmcid);
    CREATE UNIQUE INDEX v8_unique_case ON v8_cases(task,pmcid,block,series);
    CREATE UNIQUE INDEX v8_unique_pred ON v8_predictions(task,pmcid,block,series,model);
    CREATE UNIQUE INDEX v8_unique_score ON v8_scores(task,model);
    CREATE VIEW v8_catalog AS
      WITH universe AS (
        SELECT *,'v6' AS batch FROM v7_catalog
        UNION ALL BY NAME SELECT *,'v8' AS batch FROM v8_external_papers)
      SELECT p.* EXCLUDE(review_status,section,locator,evidence_zh,gap_zh),
        p.review_status AS previous_status,
        case when r.decision is null and p.review_status='extracted' then 'previous'
        else coalesce(r.decision,p.review_status) end AS review_status,
        coalesce(r.section,p.section) AS section,coalesce(r.locator,p.locator) AS locator,
        coalesce(r.evidence_zh,p.evidence_zh) AS evidence_zh,coalesce(r.gap_zh,p.gap_zh) AS gap_zh
      FROM universe p LEFT JOIN v8_review r USING(pmcid);
    CREATE VIEW v8_documents AS SELECT * FROM v6_documents UNION ALL BY NAME
        SELECT * FROM v8_external_documents;
    CREATE VIEW v8_followup AS
      SELECT pmcid,doi,topic_zh,review_status,title,locator,evidence_zh,gap_zh,url,n_supplements
      FROM v8_catalog WHERE review_status IN ('graph','unresolved');
    CREATE VIEW v8_thermal_pairs AS
      SELECT a.pmcid,a.panel AS block,a.material AS series,
         a.tm_c::double-b.tm_c::double AS x, ln(a.half_min::double/b.half_min::double) AS y
      FROM v8_external_thermal a JOIN v8_external_thermal b
        USING(pmcid,panel,temperature_c,tm_method)
      WHERE a.reference='0' AND b.reference='1' AND a.status='primary' AND b.status='primary';
    CREATE VIEW v8_recalculated AS
     WITH blocks AS (
        SELECT task,model,pmcid,block,avg(abs(predicted::double-observed::double)) AS error
        FROM v8_predictions GROUP BY ALL),
     papers AS (SELECT task,model,pmcid,avg(error) AS mae FROM blocks GROUP BY ALL)
     SELECT task,model,count(*) AS papers,avg(mae) AS mae FROM papers GROUP BY ALL;
    """)


def verify(db):
    checks = [
        (214, "select count(*) from v8_catalog"),
        (110, "select count(*) from v8_review"),
        (17, "select count(*) from v8_followup"),
        (4, "select count(*) from v8_catalog where review_status='reserved'"),
        (
            0,
            """select count(*) from (select * from v8_review where section!='external') a
          full join v7_followup b using(pmcid) where a.pmcid is null or b.pmcid is null""",
        ),
        (
            0,
            """select count(*) from (select * from v8_review where section='external') a
          full join v8_external_papers b using(pmcid) where a.pmcid is null or b.pmcid is null""",
        ),
        (
            0,
            """select count(*) from v8_review where nullif(trim(locator),'') is null
          or nullif(trim(evidence_zh),'') is null or nullif(trim(gap_zh),'') is null""",
        ),
        (
            0,
            """select count(*) from v8_external_papers where open_access is distinct from 'True'
          or retracted is distinct from 'False' or article_type!='research-article'""",
        ),
        (
            0,
            """select count(*) from v8_catalog p full join
          (select pmcid,count(*) filter(where kind='article') n,
          count(*) filter(where kind='supplement') s from v8_documents group by 1) d using(pmcid)
          where n is distinct from 1 or s is distinct from n_supplements::int""",
        ),
        (497, "select count(distinct sha256) from v8_documents"),
        (79, "select count(distinct sha256) from v8_figures"),
        (34, "select count(*) from v8_catalog where review_status='extracted'"),
        (59, "select count(*) from v8_catalog where review_status='previous'"),
        (
            0,
            """select count(*) from (select pmcid from v8_figures
             union select pmcid from v8_cases) s
          left join v8_catalog c using(pmcid) where c.partition is distinct from 'open'""",
        ),
        (0, """select count(*) from v8_cases c join v7_predictions p using(pmcid)"""),
        (27, "select count(*) from v8_thermal_pairs"),
        (9, "select count(distinct pmcid) from v8_thermal_pairs"),
        (
            0,
            """select count(*) from v8_thermal_pairs a full join
         (select * from v8_cases where task='thermal') b using(pmcid,block,series)
         where a.pmcid is null or b.pmcid is null or abs(a.x-b.x::double)>1e-8
         or abs(a.y-b.y::double)>1e-8""",
        ),
        (
            0,
            """select count(*) from v8_cases where task in
          ('competitive_elisa','binding_graph','enzyme','enzyme_graph')
          and late::double is distinct from 2*early::double""",
        ),
        (1, "select count(*) from v8_cases where task='competitive_elisa'"),
        (12, "select count(*) from v8_cases where task='binding_graph'"),
        (
            0,
            """select count(*) from v8_cases c full join
        (select task,pmcid,block,series,count(*) n from v8_predictions group by all) p
        using(task,pmcid,block,series) where c.pmcid is null or n is distinct from 5""",
        ),
        (
            0,
            """select count(*) from v8_predictions p join v8_cases c using(task,pmcid,block,series)
       where p.observed::double is distinct from c.y::double or predicted is null
       or observed is null
       or error is null or not isfinite(error::double) or not isfinite(predicted::double)
       or not isfinite(observed::double)
       or abs(error::double-abs(predicted::double-observed::double))>1e-8""",
        ),
        (
            0,
            """select count(*) from v8_scores s full join v8_recalculated r using(task,model)
       where s.model is null or r.model is null or s.papers::int is distinct from r.papers
       or s.error is null or not isfinite(s.error::double) or abs(s.error::double-r.mae)>1e-9""",
        ),
    ]
    checks.extend(
        (214, f"select count(distinct lower({k})) from v8_catalog")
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
            "where starts_with(table_name,'v8_') order by 1"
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
            raise ValueError("Changed local v8 database")
        if prev["fingerprint"] == key and QUEUE.exists() and digest(QUEUE) == prev["queue_sha256"]:
            with duckdb.connect(str(target), read_only=True) as db:
                if verify(db) != prev["summary"]:
                    raise ValueError("v8 data drift")
            return prev
    if check:
        raise ValueError("Rebuild v8")
    with TemporaryDirectory(dir=LOCAL) as tmp:
        stage = Path(tmp) / target.name
        queue = Path(tmp) / QUEUE.name
        shutil.copyfile(BASE, stage)
        with duckdb.connect(str(stage)) as db:
            build(db)
            summary = verify(db)
            db.execute(
                "COPY (SELECT * FROM v8_followup ORDER BY review_status DESC,topic_zh,pmcid) TO ? "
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
