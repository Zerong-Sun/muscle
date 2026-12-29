"""Create versioned analytical snapshots without modifying either previous database."""

import argparse
import json
import shutil
import sqlite3
import tempfile
from collections import Counter
from contextlib import closing
from pathlib import Path

from linkage import HERE, PREV, R, read, sha, verify
from register import manifest, table_name

LOCAL = PREV.parent / "2026-12-30"
SHARED = HERE / "archive"
PROGRESS = """SELECT t.*, (SELECT count(*) FROM p2_checks c
 WHERE c.task=t.task AND verdict='pass') AS passed
 FROM p2_tasks t"""
DETAIL = {
    "v2_new_evidence": """SELECT e.*, (SELECT count(*) FROM p2_evidence o
    WHERE o.fact_id=e.fact_id) AS linked_rows FROM p2_evidence e
    WHERE first_occurrence='1' AND old_id=''""",
    "v2_within_protocol": """
SELECT m.record_id AS reading_id,m.record_id,m.group_id,m.study,m.material,m.ph,
 m.admission,m.signature AS task_key,a.method,a.endpoint,a.site,a.denominator,a.unit,
 a."value" AS reading,a.source_locator,a.rights,m.multi_site,m.measurement_increment
 FROM p2_membership m JOIN a_registry a ON a.record_id=m.record_id
 WHERE m.admission='same_product_panel'
UNION ALL
SELECT m.record_id || '/yield',m.record_id,m.group_id,m.study,m.material,m.ph,
 m.admission,m.signature,d.recovery_method,'yield','',d.reference_kind,'%',
 d.recovery_pct,d.source_locator,d.licence,m.multi_site,m.measurement_increment
 FROM p2_membership m JOIN d_return_review d ON d.reference_id || '@' || d.exposure_ph=m.record_id
 WHERE m.admission='nc_fixed_process' AND m.recovery_ok='1' AND d.recovery_usable='1'
UNION ALL
SELECT m.record_id || '/composition',m.record_id,m.group_id,m.study,m.material,m.ph,
 m.admission,m.secondary,'SEC',d.composition,'','post_SEC_total','%',
 d.post_composition_pct,d.source_locator,d.licence,m.multi_site,m.measurement_increment
 FROM p2_membership m JOIN d_return_review d ON d.reference_id || '@' || d.exposure_ph=m.record_id
 WHERE m.admission='nc_fixed_process' AND m.composition_ok='1' AND d.composition_usable='1'""",
}


def quote(s):
    return '"' + s.replace('"', '""') + '"'


def connect(path):
    return sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)


def prior(full):
    if full:
        base = PREV
        info = json.loads((R / "archive/local_audit.json").read_text())["verified"]
    else:
        base = R / "archive"
        info = json.loads((base / "verification.json").read_text())
    path = base / "ph_window.sqlite"
    verify(sha(path) == info["databases"][path.name]["sha256"], "base database changed")
    return path


def new_tables(full):
    rows = manifest(full)
    yield "p2_manifest", rows
    for item in rows:
        name = table_name(item["path"])
        verify(name == item["table_name"], "changed table mapping")
        if name and (full or item["scope"] == "shared"):
            data = read(HERE / item["path"])
            verify(data and len(data) == int(item["rows"]), name)
            yield name, data


def build_sqlite(path, full):
    shutil.copyfile(prior(full), path)
    with closing(sqlite3.connect(path)) as db, db:
        for name, rows in new_tables(full):
            cols = ",".join(quote(c) + " TEXT NOT NULL" for c in rows[0])
            db.execute(f"CREATE TABLE {quote(name)} ({cols})")
            db.executemany(
                f"INSERT INTO {quote(name)} VALUES ({','.join('?' for _ in rows[0])})",
                [tuple(r.values()) for r in rows],
            )
        for t, key in [
            ("manifest", "path"),
            ("tasks", "task"),
            ("counts", "stream"),
            ("routed", "pmcid"),
            ("f_triage", "pmcid"),
        ] + (
            [
                ("membership", "record_id"),
                ("evidence", "record_id"),
                ("identity_identity", "study,material"),
            ]
            if full
            else []
        ):
            db.execute(f"CREATE UNIQUE INDEX pk_p2_{t} ON p2_{t}({key})")
        db.execute("CREATE VIEW v2_progress AS " + PROGRESS)
        if full:
            for name, query in DETAIL.items():
                db.execute(f"CREATE VIEW {name} AS {query}")


def mirror(src, dest):
    import duckdb
    import pyarrow as pa

    with closing(connect(src)) as db, closing(duckdb.connect(str(dest))) as other:
        for (name,) in db.execute(
            "SELECT name FROM sqlite_master WHERE type='table' ORDER BY name"
        ):
            cur = db.execute("SELECT * FROM " + quote(name))
            cols = [c[0] for c in cur.description]
            data = pa.table(dict(zip(cols, zip(*cur.fetchall(), strict=True), strict=True)))
            other.register("source_data", data)
            other.execute("CREATE TABLE " + quote(name) + " AS SELECT * FROM source_data")
            other.unregister("source_data")
        for (query,) in db.execute(
            "SELECT sql FROM sqlite_master WHERE type='view' ORDER BY rowid"
        ):
            other.execute(query)


def check(db, full):
    def scalar(query, expected):
        number = db.execute("SELECT " + query).fetchone()[0]
        verify(number == expected, f"{query}: {number} != {expected}")

    scalar("count(*) FROM v2_progress WHERE passed>=1", 8)
    scalar("count(*) FROM p2_checks WHERE verdict='pass'", 18)
    scalar(
        "count(*) FROM p2_routed r JOIN routed_leads t ON t.pmcid=r.pmcid AND t.target=r.target", 8
    )
    scalar(
        "count(*) FROM p2_f_triage r JOIN f_screening_log t ON "
        "lower(t.study)=lower(r.study) AND t.pmcid=r.pmcid WHERE t.batch='F02' AND "
        "t.route='F' AND t.verdict='优先复核'",
        25,
    )
    for k, v in {
        "review_rows": 254,
        "linked_old": 138,
        "new_rows": 116,
        "unique_claims": 113,
        "author_values": 68,
        "figure_points": 42,
    }.items():
        scalar(f"sum(cast({k} as integer)) FROM p2_dedup_sources", v)
    scalar(
        "count(*) FROM p2_independence WHERE validation_rows='0' AND folds='0' AND "
        "max_disjoint_groups='1' AND eligible_signatures='76'",
        2,
    )
    if full:
        scalar("count(*) FROM v2_new_evidence", 113)
        scalar("count(DISTINCT fact_id) FROM p2_evidence WHERE old_id=''", 113)
        scalar("count(*) FROM v2_new_evidence WHERE stage='baseline'", 17)
        scalar("count(*) FROM v2_new_evidence WHERE stage<>'baseline' AND quality='exact'", 52)
        scalar("count(*) FROM p2_group_checks WHERE strict<>'0'", 0)
        scalar(
            "count(*) FROM p2_membership WHERE admission<>'excluded' AND measurement_increment='1'",
            0,
        )
        scalar(
            "count(*) FROM p2_membership m JOIN h_split_manifest h ON "
            "m.record_id=h.record_id WHERE h.evaluation='new_parent' AND "
            "m.measurement_increment='0'",
            3977,
        )
        scalar(
            "count(*) FROM p2_identity_identity WHERE identity='chain' AND "
            "lot_specific_chain_verified='0'",
            16,
        )
        scalar("count(*) FROM v2_within_protocol", 3609)
        scalar("count(DISTINCT reading_id) FROM v2_within_protocol", 3609)
        scalar("count(DISTINCT task_key) FROM v2_within_protocol", 76)
        scalar(
            "count(*) FROM v2_within_protocol WHERE measurement_increment<>'0' OR "
            "reading='' OR CAST(reading AS DOUBLE) NOT BETWEEN 0 AND 100",
            0,
        )
        scalar(
            "count(*) FROM v2_within_protocol WHERE admission='same_product_panel' AND "
            "multi_site='1'",
            1008,
        )
        scalar(
            "count(*) FROM (SELECT group_id FROM v2_within_protocol WHERE "
            "admission='nc_fixed_process' GROUP BY group_id HAVING count(*)=2) pairs",
            27,
        )
        scalar(
            "count(*) FROM p2_membership WHERE unseen_parent_role IN ('train','test') "
            "OR unseen_study_role IN ('train','test')",
            0,
        )


def validate(file, full):
    duck = file.suffix == ".duckdb"
    if duck:
        import duckdb

        handle = duckdb.connect(str(file), read_only=True)
    else:
        handle = connect(file)
    with closing(handle) as db, closing(connect(prior(full))) as base:
        if not duck:
            verify(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)], "integrity")
        catalog = (
            "SELECT table_name FROM information_schema.tables WHERE table_type='BASE TABLE'"
            if duck
            else "SELECT name FROM sqlite_master WHERE type='table'"
        )
        targets = set()
        total = 0

        def compare(name, cols, values):
            nonlocal total
            cur = db.execute("SELECT * FROM " + quote(name))
            verify([x[0] for x in cur.description] == list(cols), name + " columns")
            result = cur.fetchall()
            verify(Counter(result) == Counter(values), name + " contents")
            total += len(result)
            targets.add(name)

        for (name,) in base.execute("SELECT name FROM sqlite_master WHERE type='table'"):
            cur = base.execute("SELECT * FROM " + quote(name))
            compare(name, [x[0] for x in cur.description], cur.fetchall())
        for name, rows in new_tables(full):
            compare(name, rows[0], (tuple(r.values()) for r in rows))
        verify(targets == {r[0] for r in db.execute(catalog).fetchall()}, "unexpected tables")
        check(db, full)
        return dict(
            sha256=sha(file),
            tables=len(targets),
            rows_including_audits=total,
            field_comparison="pass",
            checks="pass",
        )


def run(folder, full, check_only=False):
    folder = folder.resolve()
    verify(
        folder not in (PREV, R / "archive") and folder != (SHARED if full else LOCAL),
        "unsafe output location",
    )
    scope = "local" if full else "shared"
    filenames = ["ph_window.sqlite"] + (["ph_window.duckdb"] if full else [])
    receipt = "verification.json"

    def report(d):
        return dict(
            scope=scope,
            base_sha256=sha(prior(full)),
            manifest_sha256=sha(HERE / "manifest.csv"),
            databases={f: validate(d / f, full) for f in filenames},
        )

    if check_only:
        res = report(folder)
        verify(res == json.loads((folder / receipt).read_text()), "verification receipt changed")
    else:
        folder.mkdir(exist_ok=True, parents=True)
        verify(
            not any((folder / f).exists() for f in filenames + [receipt]),
            "use an empty output or --verify",
        )
        with tempfile.TemporaryDirectory(dir=folder) as d:
            temp = Path(d)
            build_sqlite(temp / filenames[0], full)
            if full:
                mirror(temp / filenames[0], temp / filenames[1])
            res = report(temp)
            (temp / receipt).write_text(json.dumps(res, indent=2) + "\n")
            for name in filenames + [receipt]:
                (temp / name).replace(folder / name)
    return res


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--local", action="store_true")
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    print(run(args.out or (LOCAL if args.local else SHARED), args.local, args.verify))
