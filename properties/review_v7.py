"""Compile the frozen v0.7 literature review and development evaluations on a v0.6 copy."""

import argparse
import hashlib
import json
import os
import shutil
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb

from .literature import digest
from .literature import run as check_v6

BASE = Path("outputs/properties/v6/local/properties.duckdb")
BASE_ID = "a33430f872bfcdee3a374cac28c3c4301709d2e7affb712facdb1e0ff1a4bfe4"
LOCAL = Path("outputs/properties/v7/local")
REPORT = Path("evaluations/2026-12-18/v7")
SOURCE = Path("properties/sources")
GROUPS = {
    "chem": ["arms", "readouts"],
    "enz": ["thermal", "activity", "thermal_text", "kinetics"],
    "history": ["thermal", "readouts"],
    "form": ["ph_sec", "ph_thermal", "light", "readouts"],
}
SCORES = ["predictions", "scores", "remove_one", "order", "uncertainty"]
DATA = {
    f"{g}_{name}": SOURCE / f"v7_{g}" / f"{name}.csv"
    for g, tables in GROUPS.items()
    for name in ["review", *tables]
}
DATA.update({name: REPORT / (name + ".csv") for name in SCORES})
QUEUE = REPORT / "review_queue.csv"


def pins():
    old = check_v6(check=True)
    if old["fingerprint"] != BASE_ID:
        raise ValueError("Expected the frozen v0.6 source manifest")
    paths = [
        BASE,
        *DATA.values(),
        REPORT / "replay.py",
        REPORT / "analysis_plan.md",
        REPORT / "additional.md",
        REPORT / "module_overlap.json",
        Path("properties/review_v7.py"),
        Path("properties/multienvironment.py"),
    ]
    paths.extend(path for g in GROUPS for path in sorted((SOURCE / f"v7_{g}").glob("*.py")))
    return {str(p): digest(p) for p in paths}


def check_partition(rows, expected):
    ids = [r["pmcid"] for r in rows]
    if len(set(ids)) != len(ids) or set(ids) != expected:
        raise ValueError("Duplicate, reserved or missing paper")
    for r in rows:
        if not all((r[k] or "").strip() for k in ("locator", "decision", "evidence_zh", "gap_zh")):
            raise ValueError(r["pmcid"])
    counts = Counter(r["decision"] for r in rows)
    if counts != dict(extracted=59, candidate=67, context=27, excluded=5):
        raise ValueError(counts)


def import_tables(db):
    for name, path in DATA.items():
        db.execute(
            f"""CREATE TABLE v7_{name} AS
            SELECT * FROM read_csv(?,header=true,all_varchar=true,strict_mode=true,
            delim=',',auto_detect=true)""",
            [str(path)],
        )
    union = " UNION ALL ".join(f"SELECT '{g}' AS section,* FROM v7_{g}_review" for g in GROUPS)
    db.execute("CREATE TABLE v7_review AS " + union)
    sources = " UNION ALL ".join(
        f"SELECT '{g}' AS section, pmcid,'{name}' AS source_table,count(*) AS n_rows "
        f"FROM v7_{g}_{name} GROUP BY pmcid"
        for g, tables in GROUPS.items()
        for name in tables
    )
    db.execute("CREATE VIEW v7_membership AS " + sources)
    db.execute("""
    CREATE UNIQUE INDEX review_id ON v7_review(pmcid);
    CREATE UNIQUE INDEX chem_id ON v7_chem_arms(arm_id);
    CREATE UNIQUE INDEX tm_id ON v7_form_ph_thermal(pmcid,material,ph);
    CREATE UNIQUE INDEX sec_id ON v7_form_ph_sec(pmcid,material,ph);
    CREATE UNIQUE INDEX light_id ON v7_form_light(temperature_c,light,tween80,silicone_oil);
    CREATE UNIQUE INDEX prediction_id ON v7_predictions(task,fold,panel,"case",model);
    CREATE VIEW v7_catalog AS
       SELECT p.* EXCLUDE(review_status), p.review_status AS intake_v6,
         coalesce(r.decision,p.review_status) AS review_status,
         r.section,r.locator,r.evidence_zh,r.gap_zh
       FROM v6_papers p LEFT JOIN v7_review r USING(pmcid);
    CREATE VIEW v7_followup AS
       SELECT pmcid,doi,topic_zh,title,locator,evidence_zh,gap_zh,url,n_supplements::INT AS files
       FROM v7_catalog WHERE review_status='candidate';
    CREATE VIEW v7_thermal AS
       SELECT * FROM v7_enz_thermal UNION ALL BY NAME SELECT * FROM v7_history_thermal;
    CREATE VIEW v7_eligible_thermal AS
       SELECT a.pmcid,a.panel,a.material,a.temperature_c::DOUBLE AS temp_c,a.tm_method,
         a.tm_c::DOUBLE-b.tm_c::DOUBLE AS delta_tm_c,
         ln(a.half_life_min::DOUBLE/b.half_life_min::DOUBLE) AS log_ratio,
         a.locator,b.locator AS reference_locator FROM v7_thermal a
       JOIN v7_thermal b USING(pmcid,panel,tm_method,temperature_c)
       WHERE a.status='paired' AND b.status='paired' AND a.reference='0' AND b.reference='1'
         AND a.half_life_min::DOUBLE>0 AND b.half_life_min::DOUBLE>0;
    CREATE VIEW v7_antibody_readings AS
       SELECT a.pmcid,a.material,a.arm,a.role,a.linkage,a.quality,r.domain AS channel,r.endpoint,
         r.method,r.site,r.raw_value,r.magnitude::DOUBLE AS reading,r.unit,r.denominator,r.locator
       FROM v7_chem_arms a JOIN v7_chem_readouts r USING(pmcid,arm_id)
       WHERE r.relation='='
       UNION ALL SELECT pmcid,material,arm,
         CASE WHEN arm='negative control' THEN 'control' ELSE 'treated' END AS role,
         linkage,quality,channel,endpoint,method,NULL,raw_value,
         value::DOUBLE,unit,denominator,locator
       FROM v7_form_readouts WHERE pmcid='PMC8811765' AND quality='reported';
    CREATE VIEW v7_treated AS
       SELECT pmcid,material,arm,
         count(reading) FILTER(WHERE channel='chemical') AS chemical_n,
         count(reading) FILTER(WHERE channel='physical') AS physical_n,
         count(reading) FILTER(WHERE channel='function') AS functional_n
       FROM v7_antibody_readings WHERE role='treated' AND linkage='same_arm'
        AND quality='reported' GROUP BY pmcid,material,arm
       HAVING chemical_n>0 AND functional_n>0;
    CREATE VIEW v7_triplets AS SELECT * FROM v7_treated WHERE physical_n>0;
    CREATE VIEW v7_recalculated AS
      WITH panel_error AS (
         SELECT task,model,fold,panel,avg(error::DOUBLE) AS panel_mae
         FROM v7_predictions GROUP BY ALL),
         fold_error AS (
         SELECT task,model,fold,avg(panel_mae) AS fold_mae FROM panel_error GROUP BY ALL)
      SELECT task,model,avg(fold_mae) AS mae,count(*) AS folds FROM fold_error GROUP BY ALL;
    """)


def verify(db):
    def scalar(sql):
        return db.execute(sql).fetchone()[0]

    db.execute("SELECT * FROM v7_review")
    fields = [c[0] for c in db.description]
    rows = [dict(zip(fields, r, strict=True)) for r in db.fetchall()]
    check_partition(rows, {i[0] for i in db.sql("SELECT pmcid FROM v6_extract_queue").fetchall()})
    checks = [
        (
            0,
            """SELECT count(*) FROM
            (SELECT DISTINCT section,pmcid FROM v7_membership) m FULL JOIN
            (SELECT section,pmcid FROM v7_review WHERE decision='extracted') r
            USING(section,pmcid) WHERE r.pmcid IS NULL OR m.pmcid IS NULL""",
        ),
        (
            0,
            """SELECT count(*) FROM v7_chem_readouts r ANTI JOIN v7_chem_arms a
          USING(pmcid,arm_id)""",
        ),
        (4, "SELECT count(*) FROM v7_catalog WHERE review_status='reserved'"),
        (
            0,
            """SELECT count(*) FROM v7_predictions n JOIN v7_catalog p USING(pmcid)
              WHERE p.partition='reserved'""",
        ),
        (0, """SELECT count(*) FROM v7_predictions n ANTI JOIN v7_catalog p USING(pmcid)"""),
        (
            0,
            """SELECT count(*) FROM v7_eligible_thermal e FULL JOIN
            (SELECT * FROM v7_predictions WHERE task='thermal' AND model='tm_linear') p
             ON p.pmcid=e.pmcid AND p.panel=e.panel AND p."case"=e.material
            WHERE p.pmcid IS NULL OR e.pmcid IS NULL OR
            abs(p.observed::DOUBLE-e.log_ratio)>1e-8""",
        ),
        (
            0,
            """SELECT count(*) FROM v7_scores s FULL JOIN v7_recalculated t USING(task,model)
         WHERE s.model IS NULL OR t.model IS NULL OR abs(t.mae-s.mae::DOUBLE)>0.000001
            OR s.n_folds::INT<>t.folds""",
        ),
        (
            0,
            """SELECT count(*) FROM v7_predictions WHERE
          abs(abs(observed::DOUBLE-predicted::DOUBLE)-error::DOUBLE)>1e-7""",
        ),
        (
            0,
            """SELECT count(*) FROM v7_predictions
            WHERE observed IS NULL OR predicted IS NULL OR error IS NULL
            OR NOT isfinite(observed::DOUBLE) OR NOT isfinite(predicted::DOUBLE)
            OR NOT isfinite(error::DOUBLE)""",
        ),
        (47, "SELECT count(*) FROM v7_eligible_thermal"),
        (9, "SELECT count(DISTINCT pmcid) FROM v7_eligible_thermal"),
        (23, "SELECT count(*) FROM v7_treated"),
        (21, "SELECT count(*) FROM v7_triplets"),
        (14, "SELECT count(*) FROM v7_triplets WHERE pmcid='PMC11225922'"),
        (18, "SELECT count(*) FROM v7_thermal WHERE status='temperature_conflict'"),
        (15, "SELECT count(*) FROM v7_history_readouts WHERE channel='simulation'"),
        (
            0,
            "SELECT count(*) FROM v7_form_readouts "
            "WHERE quality='not_detected' AND value IS NOT NULL",
        ),
    ]
    for expected, sql in checks:
        actual = scalar(sql)
        if actual != expected:
            raise ValueError((sql, expected, actual))
    return {
        name: scalar("SELECT count(*) FROM " + name)
        for (name,) in db.execute(
            "SELECT table_name FROM information_schema.tables "
            "WHERE starts_with(table_name,'v7_') ORDER BY 1"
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
            raise ValueError("Changed local v7 database")
        if prev["fingerprint"] == key and QUEUE.exists() and digest(QUEUE) == prev["queue_sha256"]:
            with duckdb.connect(str(target), read_only=True) as db:
                if verify(db) != prev["summary"]:
                    raise ValueError("v7 data drift")
            return prev
    if check:
        raise ValueError("Rebuild v7")
    with TemporaryDirectory(dir=LOCAL) as tmp:
        stage = Path(tmp) / target.name
        queue = Path(tmp) / QUEUE.name
        shutil.copyfile(BASE, stage)
        with duckdb.connect(str(stage)) as db:
            import_tables(db)
            summary = verify(db)
            db.execute(
                "COPY (SELECT * FROM v7_followup ORDER BY topic_zh,pmcid) TO ? "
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
