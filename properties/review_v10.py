"""Release the v0.10 retrospective audit on a checked, isolated copy of v0.9."""

import argparse
import csv
import hashlib
import json
import os
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb

from . import review_v9
from .literature import digest

ROOT = Path("outputs/properties/v10")
LOCAL = ROOT / "local"
REPORT = Path("evaluations/2026-12-19/v10")
SOURCE = Path("properties/sources")
BASE = review_v9.LOCAL / "properties.duckdb"
PARENT = "61e7d732ee6af19f2aac9633c77411809d9bf3d0b95e8b75040b2a0bc9899af9"
QUEUE = REPORT / "followup.csv"
SOURCES = ("external", "paired", "negative", "fair")
DATA = {g + "_" + p.stem: p for g in SOURCES for p in sorted((SOURCE / f"v10_{g}").glob("*.csv"))}
DATA.update({p.stem: p for p in sorted(REPORT.glob("*.csv")) if p != QUEUE})


def pins():
    if review_v9.release(check=True)["fingerprint"] != PARENT:
        raise ValueError("v0.9 source changed")
    paths = [
        BASE,
        Path("properties/review_v10.py"),
        *DATA.values(),
        REPORT / "protocol.md",
        *sorted(REPORT.glob("*_plan.md")),
        Path("evaluations/2026-12-18/v8/frozen.json"),
        SOURCE / "v10_external/candidates.txt",
        SOURCE / "v9_comparison/metrics.csv",
        SOURCE / "v7_enz/thermal.csv",
        SOURCE / "v7_history/thermal.csv",
        SOURCE / "v8_external/thermal.csv",
        SOURCE / "v9_external/thermal.csv",
    ]
    for folder in [REPORT, *(SOURCE / f"v10_{g}" for g in SOURCES)]:
        paths.extend(
            p
            for p in sorted(folder.glob("*.py"))
            if p.name != "library.py" and not p.name.startswith("test_")
        )
    paths.extend(
        SOURCE / f"v6_literature/{n}.py" for n in ["acquire", "catalogue", "screen", "search"]
    )
    for name in ("external_documents", "external_figures"):
        with DATA[name].open() as fp:
            for r in csv.DictReader(fp):
                f = Path(r["local_file"]).resolve().relative_to(Path.cwd())
                if not f.is_relative_to(ROOT) or digest(f) != r["sha256"]:
                    raise ValueError((name, f))
                paths.append(f)
    return {str(p): digest(p) for p in paths}


def build(db):
    for name, path in DATA.items():
        if not name.isidentifier():
            raise ValueError(name)
        db.execute(
            f"""CREATE TABLE v10_{name} AS SELECT * FROM read_csv(?,
            header=true,delim=',',all_varchar=true,strict_mode=true,sample_size=-1)""",
            [str(path)],
        )
    db.execute("""
    CREATE TABLE v10_review AS SELECT 'external' AS section,* FROM v10_external_review;
    CREATE UNIQUE INDEX v10_unique_review ON v10_review(pmcid);
    CREATE UNIQUE INDEX v10_unique_case ON v10_cases(case_id);
    CREATE UNIQUE INDEX v10_unique_pred ON v10_predictions(scheme,case_id,model);
    CREATE UNIQUE INDEX v10_unique_score ON v10_scores(scheme,model);
    CREATE UNIQUE INDEX v10_unique_fold ON v10_folds(scheme,fold);
    CREATE UNIQUE INDEX v10_unique_study ON v10_studies(scheme,model,pmcid);
    CREATE VIEW v10_figures AS SELECT * FROM v9_figures UNION ALL
      SELECT pmcid,sha256,local_file,url FROM v10_external_figures;
    CREATE VIEW v10_catalog AS
      WITH universe AS (
        SELECT * EXCLUDE(previous_status) FROM v9_catalog
        UNION ALL BY NAME SELECT *,'v10' AS batch FROM v10_external_papers)
      SELECT p.* EXCLUDE(review_status,section,locator,evidence_zh,gap_zh),
        p.review_status AS previous_status,
        coalesce(r.decision,p.review_status) AS review_status,
        coalesce(r.section,p.section) AS section,coalesce(r.locator,p.locator) AS locator,
        coalesce(r.evidence_zh,p.evidence_zh) AS evidence_zh,coalesce(r.gap_zh,p.gap_zh) AS gap_zh
      FROM universe p LEFT JOIN v10_review r USING(pmcid);
    CREATE VIEW v10_documents AS SELECT * FROM v9_documents UNION ALL BY NAME
        SELECT * FROM v10_external_documents;
    CREATE VIEW v10_followup AS
      SELECT pmcid,doi,topic_zh,review_status,title,locator,evidence_zh,gap_zh,url,n_supplements
      FROM v10_catalog WHERE review_status='conflict';
    CREATE VIEW v10_thermal_pairs AS
      SELECT a.pmcid,a.panel,a.material,a.temperature_c,a.tm_method,a.locator,
         b.locator AS ref_locator,a.tm_c::double-b.tm_c::double AS x,
         ln(a.half_min::double/b.half_min::double) AS y
      FROM v10_external_thermal a JOIN v10_external_thermal b
        USING(pmcid,panel,temperature_c,tm_method)
      WHERE a.reference='0' AND b.reference='1' AND a.status='primary' AND b.status='primary';
    CREATE VIEW v10_all_pairs AS
       SELECT 'v7' AS batch,pmcid,panel,delta_tm_c AS x,log_ratio AS y FROM v7_eligible_thermal
       UNION ALL SELECT 'v8',pmcid,block,x,y FROM v8_thermal_pairs
       UNION ALL SELECT 'v9',pmcid,block,x,y FROM v9_thermal_pairs
       UNION ALL SELECT 'v10',pmcid,panel,x,y FROM v10_thermal_pairs;
    CREATE VIEW v10_study_check AS
      WITH panels AS (
        SELECT scheme,model,pmcid,panel,count(*) AS n,
        avg(abs(predicted::double-observed::double)) AS mae,
        sum((sign(predicted::double)=sign(observed::double))::int) AS correct
        FROM v10_predictions GROUP BY ALL)
     SELECT scheme,model,pmcid,sum(n) AS n,avg(mae) AS mae,avg(correct/n) AS accuracy,
       sum(correct) AS correct FROM panels GROUP BY ALL;
    CREATE VIEW v10_recalculated AS
      SELECT scheme,model,count(*) AS papers,sum(n) AS n,avg(mae) AS mae,
        avg(accuracy) AS accuracy,sum(correct) AS correct FROM v10_study_check GROUP BY ALL;
    CREATE VIEW v10_paired_reported AS SELECT * FROM v10_paired_pairs WHERE quality='reported';
    CREATE VIEW v10_negative_reported AS
      SELECT * FROM v10_negative_comparisons WHERE status='reported';
    CREATE VIEW v10_negative_all AS
      SELECT pmcid,panel,material,temperature_c,ratio::double AS ratio,direction,
        near::int AS near,tm_status,locator FROM v10_negative_reported
      UNION ALL
      SELECT pmcid,pmcid||'_40_S2',material,temperature_c,ratio::double,direction,
        near::int,'not_matched',locator FROM v10_negative_extra WHERE status='checked';
    CREATE VIEW v10_transport_check AS
      WITH per_paper AS (SELECT pmcid,model,count(*) AS n,
        avg(abs(predicted::double-observed::double)) AS error
        FROM v10_transport_predictions GROUP BY ALL)
      SELECT model,count(*) AS papers,sum(n) AS materials,avg(error) AS mae
        FROM per_paper GROUP BY ALL;
    """)


def verify(db):
    checks = [
        (288, "select count(*) from v10_catalog"),
        (234, "select count(*) from v10_catalog where n_supplements::int>0"),
        (4, "select count(*) from v10_followup"),
        (4, "select count(*) from v10_catalog where review_status='reserved'"),
        (25, "select count(*) from v10_review"),
        (
            0,
            """select count(*) from v10_review a full join v10_external_papers b using(pmcid)
          where a.pmcid is null or b.pmcid is null or nullif(trim(locator),'') is null
          or nullif(trim(evidence_zh),'') is null or nullif(trim(gap_zh),'') is null
          or decision is null or decision not in
          ('external_main10','external_check10','external_other10')""",
        ),
        (
            0,
            """select count(*) from v10_external_papers where open_access is distinct from 'True'
            or retracted is distinct from 'False' or article_type!='research-article'""",
        ),
        (4, "select count(*) from v10_catalog where review_status='external_main10'"),
        (701, "select count(distinct sha256) from v10_documents"),
        (101, "select count(distinct sha256) from v10_figures"),
        (101, "select count(*) from v10_figures"),
        (
            0,
            """select count(*) from v10_catalog p full join
          (select pmcid,count(*) filter(where kind='article') n,
           count(*) filter(where kind='supplement') s from v10_documents group by 1) d using(pmcid)
          where n is distinct from 1 or s is distinct from n_supplements::int""",
        ),
        (1, "select count(*) from v10_external_quarantine"),
        (
            0,
            """select count(*) from v10_external_quarantine join v10_documents
              using(pmcid,filename)""",
        ),
        (
            0,
            """select count(*) from v10_external_formats f full join
            (select * from v10_external_documents where kind='supplement') d
            using(pmcid,sha256,filename) where d.pmcid is null or f.pmcid is null""",
        ),
        (
            0,
            """select count(*) from (select pmcid from v10_figures
             union select pmcid from v10_review union select pmcid from v10_cases
             union select pmcid from v10_fair_direct union select pmcid from v10_paired_cells
             union select pmcid from v10_negative_rows union select pmcid from v10_negative_extra) s
          left join v10_catalog c using(pmcid) where c.partition is distinct from 'open'""",
        ),
        (11, "select count(*) from v10_thermal_pairs"),
        (4, "select count(distinct pmcid) from v10_thermal_pairs"),
        (
            0,
            """select count(*) from v10_thermal_pairs a full join
          (select * from v10_cases where batch='v10') b using(pmcid,panel,locator,ref_locator)
           where a.pmcid is null or b.pmcid is null or a.tm_method is distinct from b.method
           or a.temperature_c::double is distinct from b.temperature_c::double
           or abs(a.x-b.x::double)>1e-8 or abs(a.y-b.y::double)>1e-8""",
        ),
        (
            0,
            """select count(*) from v10_thermal_pairs join v10_catalog using(pmcid)
             where review_status!='external_main10'""",
        ),
        (139, "select count(*) from v10_cases"),
        (33, "select count(distinct pmcid) from v10_cases"),
        (
            0,
            """select count(*) from v10_cases where x is null or y is null or case_id is null
          or not isfinite(x::double) or not isfinite(y::double)
          or near::int is distinct from (exp(y::double) between 0.9 and 1.1)::int""",
        ),
        (
            0,
            """with a as (select *,row_number() over
            (partition by batch,pmcid,panel order by x,y) as i from v10_all_pairs),
          b as (select *,row_number() over (partition by batch,pmcid,panel
            order by x::double,y::double) as i from v10_cases)
          select count(*) from a full join b using(batch,pmcid,panel,i)
          where a.pmcid is null or b.pmcid is null or abs(a.x-b.x::double)>1e-8
          or abs(a.y-b.y::double)>1e-8""",
        ),
        (42, "select count(*) from v10_scores"),
        (
            0,
            """select count(*) from v10_folds where train is null or test is null
          or list_has_any(string_split(train,'|'),string_split(test,'|'))
          or list_unique(string_split(train,'|'))<>n_train::int
          or list_unique(string_split(test,'|'))<>n_test::int""",
        ),
        (
            0,
            """select count(*) from v10_folds f, v10_edges e
          where scheme in ('source','category','new') and
          ((list_contains(string_split(train,'|'),e.pmcid)
             and list_contains(string_split(test,'|'),e.other))
          or (list_contains(string_split(train,'|'),e.other)
             and list_contains(string_split(test,'|'),e.pmcid)))""",
        ),
        (
            0,
            """select count(*) from v10_predictions p
          left join v10_cases c using(case_id,pmcid,panel)
          left join v10_folds f using(scheme,fold)
          where c.case_id is null or f.fold is null
          or not list_contains(string_split(f.test,'|'),p.pmcid)
          or p.observed::double is distinct from c.y::double or predicted is null
          or error is null or not isfinite(error::double) or not isfinite(predicted::double)
          or abs(error::double-abs(predicted::double-observed::double))>1e-8
          or correct::int is distinct from (sign(observed::double)=sign(predicted::double))::int
          or abs(predicted::double - case model
            when 'no_change' then 0 when 'mean' then f.mean::double
            when 'median' then f.median::double
            when 'tm_linear' then f.tm_linear::double*c.x::double
            when 'tm_median' then f.tm_median::double*c.x::double
            when 'linear_lad' then f.linear_lad::double*c.x::double
            when 'log_lad' then f.log_lad::double*sign(c.x::double)*ln(1+abs(c.x::double))
            end)>1e-8""",
        ),
        (
            0,
            """select count(*) from v10_studies s full join v10_study_check r
            using(scheme,model,pmcid) where s.pmcid is null or r.pmcid is null
            or s.n::int is distinct from r.n or s.mae is null or abs(s.mae::double-r.mae)>1e-9
            or s.accuracy is null or abs(s.accuracy::double-r.accuracy)>1e-9""",
        ),
        (
            0,
            """select count(*) from v10_scores s full join v10_recalculated r using(scheme,model)
            where s.model is null or r.model is null or s.n::int is distinct from r.n
            or s.papers::int is distinct from r.papers or s.correct::int is distinct from r.correct
            or s.mae is null or abs(s.mae::double-r.mae)>1e-9
            or s.accuracy is null or abs(s.accuracy::double-r.accuracy)>1e-9""",
        ),
        (106, "select count(*) from v10_paired_reported"),
        (
            0,
            """select count(*) from v10_paired_reported where
           abs(ln(half_min::double/reference_min::double)-log_ratio::double)>1e-8""",
        ),
        (69, "select count(*) from v10_negative_reported"),
        (74, "select count(*) from v10_negative_all"),
        (18, "select count(*) from v10_negative_all where ratio<1"),
        (1, "select count(*) from v10_negative_all where ratio=1"),
        (16, "select count(*) from v10_negative_all where near=1"),
        (2, "select count(*) from v10_negative_all where ratio<1 and tm_status='matched'"),
        (5, "select count(*) from v10_transport_check"),
        (
            0,
            """select count(*) from v10_transport_check a full join
           (select * from v10_transport where sample='all') b using(model)
           where a.model is null or b.model is null or a.papers<>11 or a.materials<>34
           or abs(a.mae-b.mae::double)>1e-9""",
        ),
        (
            1,
            """select count(*) from v10_external_pass where scope='all'
             and n='68' and hits='60'""",
        ),
        (11, "select count(*) from v10_common"),
        (3, "select count(*) from v10_fair_direct where n='50' and groups='30'"),
        (27, "select count(*) from v10_fair_ranks where n='50' and groups='30'"),
    ]
    checks.extend(
        (288, f"select count(distinct lower({k})) from v10_catalog")
        for k in ("title", "pmid", "pmcid", "doi")
    )
    for batch, n in (("v7", 47), ("v8", 27), ("v9", 54), ("v10", 11)):
        checks.append((n, f"select count(*) from v10_cases where batch='{batch}'"))
    for scheme, batch in [
        ("paper", None),
        ("source", None),
        ("category", None),
        ("replay_v8", "v8"),
        ("replay_v9", "v9"),
        ("new", "v10"),
    ]:
        subset = "batch!='v10'" if batch is None else f"batch='{batch}'"
        checks.append(
            (
                0,
                f"""select count(*) from
          (select case_id from v10_cases where {subset}) c full join
          (select case_id,count(*) n from v10_predictions where scheme='{scheme}'
           and model in ('no_change','mean','median','tm_linear','tm_median','linear_lad','log_lad')
           group by case_id) p using(case_id)
          where c.case_id is null or p.n is distinct from 7""",
            )
        )
    for n, sql in checks:
        actual = db.execute(sql).fetchone()[0]
        if actual != n:
            raise ValueError((sql, n, actual))
    return {
        t: db.execute(f"select count(*) from {t}").fetchone()[0]
        for (t,) in db.sql(
            "select table_name from information_schema.tables "
            "where starts_with(table_name,'v10_') order by 1"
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
            raise ValueError("Changed local v10 database")
        if prev["fingerprint"] == key and QUEUE.exists() and digest(QUEUE) == prev["queue_sha256"]:
            with duckdb.connect(str(target), read_only=True) as db:
                if verify(db) != prev["summary"]:
                    raise ValueError("v10 data drift")
            return prev
    if check:
        raise ValueError("Rebuild v10")
    with TemporaryDirectory(dir=LOCAL) as tmp:
        stage = Path(tmp) / target.name
        queue = Path(tmp) / QUEUE.name
        shutil.copyfile(BASE, stage)
        with duckdb.connect(str(stage)) as db:
            build(db)
            summary = verify(db)
            db.execute(
                "COPY (SELECT * FROM v10_followup ORDER BY review_status DESC,topic_zh,pmcid) TO ? "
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
