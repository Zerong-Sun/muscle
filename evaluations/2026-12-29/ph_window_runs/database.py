"""Build an isolated SQLite snapshot, verify every field, and mirror locally to DuckDB."""

import argparse
import json
import sqlite3
import tempfile
from collections import Counter
from contextlib import closing
from pathlib import Path

from ledger import HERE, ROOT, TASKS, digest, rows

LOCAL = ROOT / "outputs/properties/ph_window/2026-12-29"
SHARED = HERE / "archive"
META = (
    "task_results",
    "acceptance",
    "artifacts",
    "inputs",
    "source_reconciliation",
    "routed_leads",
)
VIEWS = {
    "v_progress": """SELECT t.task, t.title, t.status, t.delivered_at,
        (SELECT count(*) FROM acceptance a WHERE a.task=t.task AND decision='pass') AS passed,
        (SELECT count(*) FROM artifacts f WHERE f.task=t.task AND scope='local') AS local_files,
        t.result, t.limitations FROM task_results t""",
    "v_follow_up": """SELECT task, detail FROM task_events WHERE event='limitation'""",
}
FULL_VIEWS = {
    "v_a_keys": """SELECT record_id,study,source_row_key,'core' AS origin FROM a_registry
        UNION ALL SELECT record_id,study,source_row_key,'support' AS origin FROM a_support""",
    "v_c_to_a": """SELECT c.readout_id,c.study,c.match_status,c.a_record_id,a.origin
        FROM c_alkaline_readouts c JOIN v_a_keys a ON a.record_id=c.a_record_id""",
    "v_return_window": """SELECT d.study,d.material,d.reference_id,d.reference_kind,
        CAST(d.exposure_ph AS DOUBLE) AS exposure_ph, d.hours, d.exposure_temp,
        d.return_ph,d.post_delay_h,d.fraction,d.recovery_method,d.composition,d.flag,
        CAST(NULLIF(d.recovery_pct,'') AS DOUBLE) AS recovery_pct,
        CAST(NULLIF(d.post_composition_pct,'') AS DOUBLE) AS post_composition_pct,
        CASE WHEN d.recovery_usable='1' AND d.composition_usable='1' THEN 1 ELSE 0 END
            AS paired_after_qc,
        g.status,g.failed,g.missing,g.min_recovery_pct,g.op,g.composition_limit_pct,d.source
        FROM d_return_review d JOIN g_observed_windows g
        USING (study,material,reference_id,exposure_ph,hours,return_ph,post_delay_h,fraction)""",
    "v_time_diagnostic": """SELECT g.*, a.method,a.stage,a.denominator,a.temperature_c
        FROM g_time_forward g JOIN a_registry a ON g.train_id=a.record_id
        JOIN a_registry b ON g.test_id=b.record_id
        WHERE a.series_id=b.series_id AND b.series_id=g.series_id
        AND a.evaluable='1' AND b.evaluable='1'
        AND CAST(a.hours AS DOUBLE)<CAST(b.hours AS DOUBLE)
        AND CAST(g.observed AS DOUBLE)=CAST(b."value" AS DOUBLE)
        AND CAST(g.predicted AS DOUBLE)=CAST(a."value" AS DOUBLE)""",
    "v_three_stage": """SELECT p.pair_id,p.study,p.trajectory_id,p.status,
        p.strict_eligible,p.fixed_ph_numeric_triplet,p.quant_gaps,p.recovery_fraction,
        b.record_id AS baseline_id,d.record_id AS during_id,r.record_id AS returned_id
        FROM b_recovery_pairs p
        LEFT JOIN b_recovery_stages b ON b.record_id=p.baseline_id
        LEFT JOIN b_recovery_stages d ON d.record_id=p.during_id
        LEFT JOIN b_recovery_stages r ON r.record_id=p.returned_id""",
}


def ident(s):
    return '"' + s.replace('"', '""') + '"'


def require(test, message):
    if not test:
        raise ValueError(message)


def tables(full):
    # Empty source cells stay empty. Fixed numeric casts are confined to named views.
    for key in META:
        yield key, rows(HERE / (key + ".csv"))
    if full:
        for r in rows(HERE / "inputs.csv"):
            require(digest(ROOT / r["path"]) == r["sha256"], "source changed: " + r["path"])
    receipts = {}
    events = []
    for t in rows(HERE / "task_results.csv"):
        k = t["task"]
        p = HERE / t["receipt"]
        require(digest(p) == t["receipt_sha256"], k + " receipt changed")
        h = json.loads(p.read_text())
        require(h["status"] == "ready" and h["task"] == k, k + " not ready")
        receipts[k] = h
        for event, notes in [
            ("receipt", [t["receipt"]]),
            ("check", h["checks"]),
            ("limitation", h["open_items"]),
            ("accepted", [t["result"]]),
        ]:
            for i, note in enumerate(notes, 1):
                events.append(
                    dict(
                        task=k,
                        event=event,
                        ordinal=str(i),
                        detail=note,
                        receipt_time=t["delivered_at"],
                    )
                )
    yield "task_events", events
    artifacts = rows(HERE / "artifacts.csv")
    expected = {k + "/" + n for k, h in receipts.items() for n in h["files"] + ["handoff.json"]}
    require(expected == {r["path"] for r in artifacts}, "manifest mismatch")
    for r in artifacts:
        p = HERE / r["path"]
        h = receipts[r["task"]]
        require((r["scope"] == "local") == (p.name in h["local_only"]), r["path"])
        if p.name != "handoff.json":
            require(h["sha256"][p.name] == r["sha256"], "hash mismatch in ledger")
        if r["scope"] == "local" and not full:
            continue
        require(digest(p) == r["sha256"], f"artifact changed: {p}")
        if r["table_name"]:
            data = rows(p)
            require(len(data) == int(r["nrows"]), r["path"])
            yield r["table_name"], data


def check_sql(db, full):
    def scalar(sql):
        return db.execute(sql).fetchone()[0]

    def count(table, clause=""):
        return scalar("SELECT count(*) FROM " + table + " " + clause)

    counts = {
        "task_results": 8,
        "acceptance": 26,
        "v_progress": 8,
        "routed_leads": 8,
        "inputs": 2,
        "a_coverage": 85,
        "a_single_ph": 80,
        "a_multi_time": 13,
        "b_albumin_trajectories": 10,
        "b_screening_log": 9,
        "c_source_review": 26,
        "c_alkaline_gaps": 272,
        "d_source_review": 16,
        "e_thermal_endpoints": 3,
        "e_auxiliary_tasks": 5,
        "f_screening_log": 86,
        "g_predictions": 12,
        "g_review_replay": 55,
        "h_identity": 102,
    }
    if full:
        counts.update(
            a_registry=3937,
            v_a_keys=5950,
            b_recovery_stages=337,
            v_three_stage=195,
            c_alkaline_readouts=1587,
            v_c_to_a=1445,
            d_extension=58,
            d_panel_links=42,
            e_camsol_local=51,
            f_mixtures=174,
            f_comparisons=220,
            g_case_results=15,
            v_return_window=40,
            v_time_diagnostic=8,
            h_split_manifest=8030,
        )
    for t, n in counts.items():
        require(count(t) == n, t)
    require(
        {r[0] for r in db.execute("SELECT task FROM task_results").fetchall()} == set(TASKS),
        "tasks",
    )
    require(
        count(
            "v_progress v JOIN task_results t ON v.task=t.task",
            "WHERE v.passed<>CAST(t.criteria AS INTEGER) OR t.status<>'accepted'",
        )
        == 0,
        "coverage",
    )
    require(count("acceptance", "WHERE decision<>'pass'") == 0, "criteria")
    require(count("g_review_replay", "WHERE changed<>'0'") == 0, "QC replay")
    require(count("h_leakage_checks", "WHERE result='pass'") == 16, "independence checks")
    require(
        scalar("SELECT SUM(CAST(n_eligible AS INTEGER)) FROM e_thermal_endpoints") == 108, "thermal"
    )
    if not full:
        excluded = {
            r[0]
            for r in db.execute("SELECT table_name FROM artifacts WHERE scope='local'").fetchall()
        }
        names = {
            r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()
        }
        require(not excluded.intersection(names), "local-only tables in release")
        return counts
    for name, key in [
        ("v_a_keys", "record_id"),
        ("v_a_keys", "source_row_key"),
        ("b_recovery_stages", "record_id"),
        ("b_recovery_pairs", "pair_id"),
        ("f_mixtures", "record_id"),
        ("g_case_results", "case_id"),
        ("v_return_window", "reference_id,exposure_ph"),
    ]:
        require(
            count("(SELECT DISTINCT " + key + " FROM " + name + ") u") == count(name),
            name + " duplicate " + key,
        )
    for source, key, target in [
        ("a_registry", "control_record_id", "v_a_keys"),
        ("f_comparisons", "reference_id", "f_mixtures"),
        ("f_comparisons", "treatment_id", "f_mixtures"),
        *[
            ("b_recovery_pairs", k, "b_recovery_stages")
            for k in ("baseline_id", "during_id", "returned_id", "context_id")
        ],
    ]:
        require(
            count(
                f"{source} r LEFT JOIN {target} s ON r.{key}=s.record_id",
                f"WHERE r.{key}<>'' AND s.record_id IS NULL",
            )
            == 0,
            source + " " + key,
        )
    require(count("a_registry", "WHERE domain='physical'") == 194, "A physical")
    require(count("a_registry", "WHERE domain='chemical'") == 3743, "A chemical")
    require(scalar("SELECT COUNT(DISTINCT group_id) FROM a_registry") == 167, "A groups")
    require(
        count(
            "v_three_stage",
            "WHERE strict_eligible='1' OR fixed_ph_numeric_triplet='1' OR recovery_fraction<>''",
        )
        == 0,
        "B",
    )
    require(count("c_alkaline_readouts", "WHERE match_status='new_condition_candidate'") == 5, "C")
    require(count("v_return_window", "WHERE paired_after_qc=1") == 37, "D pair")
    require(count("v_return_window", "WHERE status='pass'") == 3, "G pass")
    require(count("g_case_results", "WHERE matched<>'1'") == 0, "G cases")
    require(count("h_split_manifest", "WHERE role='not_evaluable'") == 7954, "H")
    return counts


def fill(db, full):
    for table, data in tables(full):
        names = list(data[0])
        require(
            None not in names and all(None not in r and None not in r.values() for r in data), table
        )
        columns = ",".join(ident(k) + " TEXT NOT NULL" for k in names)
        db.execute(f"CREATE TABLE {ident(table)} ({columns})")
        db.executemany(
            f"INSERT INTO {ident(table)} VALUES ({','.join('?' for k in names)})",
            [tuple(r.values()) for r in data],
        )
    for table, key in [
        ("task_results", "task"),
        ("artifacts", "path"),
        ("acceptance", "criterion"),
        ("source_reconciliation", "study_key"),
    ]:
        db.execute(f"CREATE UNIQUE INDEX pk_{table} ON {table}({key})")
    if full:
        for name, key in [
            ("a_registry", "record_id"),
            ("a_support", "record_id"),
            ("b_recovery_stages", "record_id"),
            ("f_mixtures", "record_id"),
            ("d_return_review", "reference_id,exposure_ph"),
        ]:
            db.execute(f"CREATE UNIQUE INDEX pk_{name} ON {name}({key})")
    for name, query in (VIEWS | (FULL_VIEWS if full else {})).items():
        db.execute(f"CREATE VIEW {name} AS {query}")
    db.commit()


def validate(file, full):
    duck = file.suffix == ".duckdb"
    if duck:
        import duckdb

        handle = duckdb.connect(str(file), read_only=True)
    else:
        handle = sqlite3.connect(file.as_uri() + "?mode=ro", uri=True)
    with closing(handle) as db:
        if not duck:
            require(db.execute("PRAGMA integrity_check").fetchone() == ("ok",), "integrity")
        total = 0
        seen = []
        for name, data in tables(full):
            cur = db.execute("SELECT * FROM " + ident(name))
            require([v[0] for v in cur.description] == list(data[0]), "columns " + name)
            require(
                Counter(cur.fetchall()) == Counter(tuple(r.values()) for r in data), "data " + name
            )
            total += len(data)
            seen.append(name)
        catalog = (
            "information_schema.tables WHERE table_type='BASE TABLE'"
            if duck
            else "sqlite_master WHERE type='table'"
        )
        objects = db.execute(
            "SELECT " + ("table_name" if duck else "name") + " FROM " + catalog
        ).fetchall()
        require({r[0] for r in objects} == set(seen), "unexpected tables")
        counts = check_sql(db, full)
        return dict(
            file=file.name,
            sha256=digest(file),
            tables=len(seen),
            rows_including_audits=total,
            integrity="pass",
            field_comparison="pass",
            checks=counts,
        )


def mirror(src, dst):
    import duckdb
    import pyarrow as pa

    with (
        closing(sqlite3.connect(src.as_uri() + "?mode=ro", uri=True)) as s,
        closing(duckdb.connect(str(dst))) as db,
    ):
        for (name,) in s.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name"):
            cur = s.execute("SELECT * FROM " + ident(name))
            headers = [c[0] for c in cur.description]
            arrow = pa.table(dict(zip(headers, zip(*cur.fetchall(), strict=True), strict=True)))
            db.register("source_data", arrow)
            db.execute("CREATE TABLE " + ident(name) + " AS SELECT * FROM source_data")
            db.unregister("source_data")
        for name, query in (VIEWS | FULL_VIEWS).items():
            db.execute(f"CREATE VIEW {name} AS {query}")


def run(directory, full, verify=False):
    prefix = "local" if full else "shared"
    sqlite = directory / "ph_window.sqlite"
    duck = directory / "ph_window.duckdb"
    output = [sqlite, duck] if full else [sqlite]
    receipt = directory / "verification.json"
    if verify:
        known = json.loads(receipt.read_text())
        for p in output:
            result = validate(p, full)
            require(known["databases"][p.name] == result, "snapshot changed: " + p.name)
        return known
    directory.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        staged = Path(tmp)
        with closing(sqlite3.connect(staged / sqlite.name)) as db:
            fill(db, full)
        info = {sqlite.name: validate(staged / sqlite.name, full)}
        if full:
            mirror(staged / sqlite.name, staged / duck.name)
            info[duck.name] = validate(staged / duck.name, full)
        report = dict(scope=prefix, databases=info)
        (staged / receipt.name).write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n")
        for p in output + [receipt]:
            (staged / p.name).replace(p)
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument(
        "--local", action="store_true", help="include local-only data, require both original stores"
    )
    cli.add_argument("--out", type=Path)
    cli.add_argument("--verify", action="store_true", help="read-only field-by-field verification")
    args = cli.parse_args()
    dest = (args.out or (LOCAL if args.local else SHARED)).resolve()
    if args.local and (dest == SHARED or dest.is_relative_to(SHARED)):
        raise ValueError("the shared archive cannot contain local rows")
    result = run(dest, args.local, args.verify)
    print(
        result["scope"],
        {n: (v["tables"], v["rows_including_audits"]) for n, v in result["databases"].items()},
    )
