"""Build and verify an append-only local v0.6 data room without altering legacy labels."""

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb

BASE = Path("outputs/properties/v5/local/properties.duckdb")
BASE_HASH = "66e25f53502b709188e3f1c5a08f2c6020d25cdd20a147ef31b570271ead3a6c"
OUT = Path("outputs/properties/v6")
LOCAL = OUT / "local"
SRC = Path("properties/sources")
LIT = SRC / "v6_literature"
CHEM = SRC / "v6_chemistry"
AUDIT = SRC / "v6_audit"
EVAL = Path("evaluations/2026-12-18")
INITIAL = "20261218"
CATALOG = ("papers", "documents", "queries", "table_index")
STATIC = {
    "audit_papers": AUDIT / "papers.csv",
    "audit_records": AUDIT / "records.csv",
    "s2_correction": AUDIT / "frataxin.csv",
    "chemistry": CHEM / "panels.tsv",
    "proxy": CHEM / "proxy.tsv",
    "unmatched": CHEM / "unmatched.tsv",
    "supplement_review": CHEM / "supplement.tsv",
    "sec": LIT / "sec.csv",
    "physics": LIT / "physics.csv",
    "md_summary": LIT / "md_check.csv",
    "md_series": OUT / "cache" / INITIAL / "md.csv",
    "hewl_quarantine": LIT / "hewl_quarantine.csv",
    "supplement_extras": LIT / "extras.csv",
    "folds": EVAL / "models_v6/folds.csv",
    "structures": EVAL / "models_v6/structures.csv",
    "transfer": EVAL / "v6/transfer.csv",
}


def digest(path):
    with Path(path).open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def csvrows(path):
    with path.open(newline="", encoding="utf-8") as fp:
        yield from csv.DictReader(fp)


def snapshots():
    return [LIT] + sorted(
        p
        for p in LIT.iterdir()
        if p.is_dir() and re.fullmatch(r"\d{8}", p.name) and (p / "papers.csv").exists()
    )


def check_assets(docs):
    hashes = set()
    for row in docs:
        file = Path(row["local_file"])
        if not file.resolve().is_relative_to(OUT.resolve()) or row["status"] != "verified":
            raise ValueError(f"Unverified path {file}")
        if file.stat().st_size != int(row["size"]) or digest(file) != row["sha256"]:
            raise ValueError(f"Changed file {file}")
        hashes.add(row["sha256"])
    return len(hashes)


def check_identifiers(rows):
    seen = {k: set() for k in ("doi", "pmid", "pmcid", "title")}
    for r in rows:
        for key, values in seen.items():
            val = r[key].strip().casefold()
            if key == "title":
                val = re.sub(r"[^\w]+", "", val)
            if not val or val in values:
                raise ValueError(f"Missing or duplicate {key}: {val}")
            values.add(val)
        if (
            r["partition"] not in ("open", "reserved")
            or r["open_access"] != "True"
            or r["retracted"] != "False"
        ):
            raise ValueError(r["pmcid"])
    return len(seen["doi"])


def inputs(folders):
    if digest(BASE) != BASE_HASH:
        raise ValueError("Unexpected v5 snapshot")
    check_identifiers(r for folder in folders for r in csvrows(folder / "papers.csv"))
    check_assets(
        r
        for f in [*(folder / "documents.csv" for folder in folders), STATIC["supplement_extras"]]
        for r in csvrows(f)
    )
    files = [
        Path("properties/literature.py"),
        BASE,
        *STATIC.values(),
        *(p / (n + ".csv") for p in folders for n in CATALOG),
    ]
    return {str(f): digest(f) for f in files}


def load(db, name, files):
    sep = "\t" if files[0].suffix == ".tsv" else ","
    # Keep literal labels, raw assay units and IDs. Never infer dates for protocol fields.
    db.execute(
        f"CREATE TABLE v6_{name} AS SELECT * FROM read_csv(?, header=true, "
        "delim=?, all_varchar=true, strict_mode=true, union_by_name=true)",
        [[str(f) for f in files], sep],
    )


def views(db):
    db.execute("""
    UPDATE v6_papers SET review_status='physics' WHERE partition='open'
      AND pmcid IN (SELECT pmcid FROM v6_physics);
    ALTER TABLE v6_papers ADD PRIMARY KEY (pmcid);
    CREATE UNIQUE INDEX v6_doi ON v6_papers(doi);
    CREATE UNIQUE INDEX v6_pmid ON v6_papers(pmid);
    CREATE UNIQUE INDEX v6_document_key ON v6_documents(pmcid,filename);
    CREATE UNIQUE INDEX v6_chem_key ON v6_chemistry(pmcid,material,arm);
    CREATE UNIQUE INDEX v6_sec_key ON v6_sec(pmcid,material,arm);
    CREATE UNIQUE INDEX v6_audit_key ON v6_audit_records(source_row);
    CREATE VIEW v6_development_tm AS
      SELECT * EXCLUDE (tm,dtm,development_tm_c,ph),CAST(ph AS DOUBLE) AS ph,
       CAST(development_tm_c AS DOUBLE) AS tm_c FROM v6_audit_records
      WHERE decision IN ('development_only','use_s2_only') AND development_tm_c IS NOT NULL;
    CREATE VIEW v6_chem_treated AS
      SELECT * FROM v6_chemistry WHERE role='treated' AND quality='reported';
    CREATE VIEW v6_three_readouts AS
      SELECT c.*,s.sec_monomer_raw_pct,s.sec_relation,
        CAST(s.sec_monomer_pct AS DOUBLE) AS sec_monomer_pct,
        CAST(s.binding_pct AS DOUBLE) AS binding_pct, s.locator AS sec_locator
      FROM v6_chemistry c JOIN v6_sec s USING (pmcid,material,arm);
    CREATE VIEW v6_chem_readouts AS
      WITH channels AS (
        SELECT pmcid,material,arm,'chemical' AS channel,chemistry_json AS vals FROM v6_chemistry
        UNION ALL SELECT pmcid,material,arm,'functional',function_json FROM v6_chemistry)
      SELECT c.* EXCLUDE(vals),cast(j.key AS INTEGER) AS position_in_arm,
        j.value->>'method' AS method,j.value->>'endpoint' AS endpoint,j.value->>'site' AS site,
        j.value->>'raw_value' AS raw_value, CAST(j.value->>'magnitude' AS DOUBLE) AS magnitude,
        j.value->>'relation' AS relation,j.value->>'unit' AS unit,
        j.value->>'denominator' AS denominator,j.value->>'locator' AS locator
      FROM channels c, LATERAL json_each(c.vals) j;
    CREATE VIEW v6_md_numeric AS
      SELECT pmcid,arm,pressure_mpa::DOUBLE AS pressure_mpa,time_ns::DOUBLE AS time_ns,
        total_nm2::DOUBLE AS total_nm2,hydrophobic_nm2::DOUBLE AS hydrophobic_nm2,
        hydrophilic_nm2::DOUBLE AS hydrophilic_nm2,coil_n::INT AS coil_n,sheet_n::INT AS sheet_n,
        bend_n::INT AS bend_n,turn_n::INT AS turn_n,try_cast(helix_n AS INT) AS helix_n,
        try_cast(helix_n AS INT) IS NULL AS invalid_helix,s2_row,s3_row FROM v6_md_series;
    CREATE VIEW v6_extract_queue AS
      WITH q AS (SELECT pmcid, count(*) FILTER (WHERE signals LIKE '%chemical%' AND
         signals LIKE '%function%') AS co_mentions, count(*) FILTER (WHERE signals LIKE '%ph%'
         OR signals LIKE '%heat%' OR signals LIKE '%pressure%') AS condition_tables
         FROM v6_table_index GROUP BY pmcid)
      SELECT p.*,coalesce(co_mentions,0) AS co_mentions,
        coalesce(condition_tables,0) AS condition_tables
      FROM v6_papers p LEFT JOIN q USING(pmcid) WHERE p.partition='open'
        AND p.review_status='indexed';
    CREATE VIEW v6_supplements AS
      SELECT pmcid,filename,url,local_file,sha256,size::BIGINT AS bytes,'library' AS scope
        FROM v6_documents WHERE kind='supplement'
      UNION ALL SELECT pmcid,filename,url,local_file,sha256,size::BIGINT,scope
        FROM v6_supplement_extras;
    """)


def validate(db):
    def number(sql):
        return db.execute(sql).fetchone()[0]

    constraints = {
        "SELECT count(*) FROM v6_documents d ANTI JOIN v6_papers p USING(pmcid)": 0,
        (
            "SELECT count(*) FROM v6_papers p WHERE (SELECT count(*) FROM "
            "v6_documents d WHERE d.pmcid=p.pmcid AND kind='article')<>1 OR (SELECT "
            "count(*) FROM v6_documents d WHERE d.pmcid=p.pmcid AND "
            "kind='supplement')<>p.n_supplements::INT"
        ): 0,
        (
            "SELECT count(*) FROM v6_chemistry c LEFT JOIN v6_papers p USING(pmcid) "
            "WHERE c.study_id IS DISTINCT FROM p.doi OR p.partition<>'open'"
        ): 0,
        (
            "SELECT count(*) FROM v6_papers WHERE partition='reserved' AND "
            "(review_status<>'reserved' OR n_tables IS NOT NULL OR n_paired::INT>0)"
        ): 0,
        (
            "SELECT count(*) FROM v6_table_index t JOIN v6_papers p USING(pmcid) "
            "WHERE p.partition='reserved'"
        ): 0,
        "SELECT count(*) FROM v6_development_tm": 240,
        "SELECT count(*) FROM v6_development_tm WHERE uniprotkb='P00698'": 0,
        "SELECT count(*) FROM v6_hewl_quarantine": 117,
        "SELECT count(*) FROM v6_s2_correction WHERE legacy_tm_c::DOUBLE<>s2_tm_c::DOUBLE": 3,
        "SELECT count(*) FROM v6_chem_readouts WHERE channel='chemical'": 666,
        "SELECT count(*) FROM v6_chem_readouts WHERE channel='functional'": 119,
        "SELECT count(*) FROM v6_chem_treated": 23,
        "SELECT count(*) FROM v6_three_readouts": 37,
        "SELECT count(*) FROM v6_three_readouts WHERE quality='reported' AND role='treated'": 20,
        "SELECT count(*) FROM v6_physics": 75,
        "SELECT count(DISTINCT sample) FROM v6_physics": 15,
        "SELECT count(*) FROM v6_md_numeric": 2500,
        "SELECT count(*) FROM v6_md_numeric WHERE invalid_helix": 5,
        "SELECT count(*) FROM v6_md_summary WHERE NOT rounded_match::BOOL": 0,
        (
            "SELECT sum(comparisons::INT) FROM v6_folds WHERE cohort='screened_s2' AND model='zero'"
        ): 857,
        "SELECT count(*) FROM v6_transfer": 70,
    }
    for sql, n in constraints.items():
        got = number(sql)
        if got != n:
            raise ValueError((sql, got, n))
    summary = {
        t: number("SELECT count(*) FROM " + t)
        for (t,) in db.execute(
            "SELECT table_name FROM information_schema.tables WHERE "
            "starts_with(table_name,'v6_') ORDER BY 1"
        ).fetchall()
    }
    summary["distinct_supplement_files"] = number(
        "SELECT count(DISTINCT sha256) FROM v6_supplements"
    )
    summary["papers_with_supplements"] = number(
        "SELECT count(*) FROM v6_papers WHERE n_supplements::INT>0"
    )
    return summary


def run(check=False, local=LOCAL):
    folders = snapshots()
    manifest = inputs(folders)
    fingerprint = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()
    target = local / "properties.duckdb"
    local.mkdir(exist_ok=True, parents=True)
    if target.exists():
        previous = json.loads((local / "release.json").read_text())
        if digest(target) != previous["database_sha256"]:
            raise ValueError("Changed local database. Preserve it before refreshing.")
        if previous["fingerprint"] == fingerprint:
            with duckdb.connect(str(target), read_only=True) as db:
                if validate(db) != previous["summary"]:
                    raise ValueError("Summary mismatch")
            return previous
    if check:
        raise ValueError("Database needs rebuild")
    with TemporaryDirectory(dir=local) as tmp:
        stage = Path(tmp) / "properties.duckdb"
        shutil.copyfile(BASE, stage)
        with duckdb.connect(str(stage)) as db:
            for n in CATALOG:
                load(db, n, [p / (n + ".csv") for p in folders])
            for n, p in STATIC.items():
                load(db, n, [p])
            views(db)
            summary = validate(db)
        release = dict(
            fingerprint=fingerprint, database_sha256=digest(stage), inputs=manifest, summary=summary
        )
        if target.exists():
            archive = local / "history" / previous["database_sha256"]
            archive.mkdir(exist_ok=True, parents=True)
            for f in [target, local / "release.json"]:
                if not (archive / f.name).exists():
                    shutil.copyfile(f, archive / f.name)
        meta = Path(tmp) / "release.json"
        meta.write_text(json.dumps(release, indent=2) + "\n")
        os.replace(stage, target)
        os.replace(meta, local / "release.json")
    return release


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    print(json.dumps(run(p.parse_args().check)["summary"], indent=2))
