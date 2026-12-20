"""Build or verify SQLite and DuckDB copies of the archived retention statistics."""

import argparse
import csv
import hashlib
import io
import json
import math
import re
import sqlite3
from collections import Counter
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path

import duckdb

ROOT = Path(__file__).resolve().parent
INPUTS = (("benchmark/data", "data_"), ("benchmark/evidence", "evidence_"), ("tables", ""))
INVENTORY = ("table_name", "source_csv", "sha256", "rows", "columns", "column_types")
IDENTIFIER = re.compile(
    r"(?:^|_)(?:id|key|code|accession|doi|sha256|hash|version|date|source|scope|method|label)$",
    re.I,
)
NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")


def quote(name):
    return '"' + name.replace('"', '""') + '"'


def data_type(name, values):
    # Protect identifiers, leading zeroes, out-of-range integers and mixed fields.
    present = [x for x in values if x != ""]
    if not present or IDENTIFIER.search(name) or not all(map(NUMBER.fullmatch, present)):
        return "TEXT"
    integers = [int(x) for x in present if re.fullmatch(r"-?[0-9]+", x)]
    if len(integers) == len(present):
        return "BIGINT" if all(-(2**63) <= i < 2**63 for i in integers) else "TEXT"
    if any(abs(i) > 2**53 for i in integers) or not all(math.isfinite(float(x)) for x in present):
        return "TEXT"
    return "DOUBLE"


@dataclass
class Table:
    name: str
    source: str
    digest: str
    columns: dict
    rows: list

    def inventory_row(self):
        return [
            self.name,
            self.source,
            self.digest,
            str(len(self.rows)),
            str(len(self.columns)),
            json.dumps(self.columns, ensure_ascii=False),
        ]


def read_table(path, prefix):
    raw = path.read_bytes()
    reader = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    header = next(reader, [])
    if (
        not header
        or any(not c.strip() for c in header)
        or len(set(map(str.casefold, header))) != len(header)
    ):
        raise ValueError(f"{path}: blank or duplicate column names")
    records = []
    for row in reader:
        if len(row) != len(header):
            raise ValueError(f"{path}:{reader.line_num}: expected {len(header)} fields")
        records.append(row)
    types = {c: data_type(c, [row[i] for row in records]) for i, c in enumerate(header)}
    convert = [{"BIGINT": int, "DOUBLE": float, "TEXT": str}[t] for t in types.values()]
    rows = [
        tuple(f(v) if v != "" else None for f, v in zip(convert, row, strict=True))
        for row in records
    ]
    return Table(
        prefix + path.stem,
        path.relative_to(ROOT).as_posix(),
        hashlib.sha256(raw).hexdigest(),
        types,
        rows,
    )


def sources():
    tables = {}
    for subdir, prefix in INPUTS:
        paths = sorted((ROOT / subdir).glob("*.csv"))
        if not paths:
            raise ValueError(f"No CSV files in {subdir}/")
        for path in paths:
            table = read_table(path, prefix)
            if table.name.casefold() in tables:
                raise ValueError(f"Duplicate table: {table.name}")
            tables[table.name.casefold()] = table
    return list(tables.values())


def populate(db, tables):
    db.execute("BEGIN TRANSACTION")
    for table in tables:
        fields = ", ".join(f"{quote(c)} {t}" for c, t in table.columns.items())
        db.execute(f"CREATE TABLE {quote(table.name)} ({fields})")
        if table.rows:
            placeholders = ", ".join("?" for _ in table.columns)
            db.executemany(f"INSERT INTO {quote(table.name)} VALUES ({placeholders})", table.rows)
    db.commit()


def check_tables(db, tables, list_sql):
    names = {row[0] for row in db.execute(list_sql).fetchall()}
    if names != {t.name for t in tables}:
        raise ValueError("Database table list differs from CSV sources")
    for table in tables:
        schema = db.execute("SELECT name, type FROM pragma_table_info(?)", [table.name]).fetchall()
        expected = [(k, "VARCHAR" if v == "TEXT" else v) for k, v in table.columns.items()]
        if [(k, "VARCHAR" if v == "TEXT" else v) for k, v in schema] != expected:
            raise ValueError(f"{table.name}: schema mismatch")
        result = db.execute(f"SELECT * FROM {quote(table.name)}").fetchall()
        # SQL has no implicit order. Count repeated rows instead of using a set.
        if Counter(result) != Counter(table.rows):
            raise ValueError(f"{table.name}: count or value mismatch")


def verify(out):
    tables = sources()
    with (out / "inventory.csv").open(encoding="utf-8", newline="") as f:
        if list(csv.reader(f, strict=True)) != [list(INVENTORY)] + [
            t.inventory_row() for t in tables
        ]:
            raise ValueError("Inventory differs from CSV sources")
    uri = (out / "evaluation.sqlite").resolve().as_uri() + "?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as db:
        if db.execute("PRAGMA integrity_check").fetchall() != [("ok",)]:
            raise ValueError("SQLite integrity check failed")
        check_tables(db, tables, "SELECT name FROM sqlite_master WHERE type = 'table'")
    with duckdb.connect(str(out / "evaluation.duckdb"), read_only=True) as db:
        check_tables(
            db,
            tables,
            "SELECT table_name FROM information_schema.tables WHERE table_schema = 'main'",
        )
    count = sum(len(t.rows) for t in tables)
    print(f"Verified {len(tables)} tables, {count} rows per database in {out}")


def build(out):
    if out.exists() or out.is_symlink():
        raise FileExistsError(f"Choose a new output directory: {out}")
    tables = sources()
    out.mkdir(parents=True, exist_ok=False)
    with closing(sqlite3.connect(out / "evaluation.sqlite")) as db:
        populate(db, tables)
    with duckdb.connect(str(out / "evaluation.duckdb")) as db:
        populate(db, tables)
    with (out / "inventory.csv").open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(INVENTORY)
        writer.writerows(t.inventory_row() for t in tables)
    verify(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, metavar="OUT")
    parser.add_argument(
        "--verify", action="store_true", help="only check an existing directory, read-only"
    )
    args = parser.parse_args()
    try:
        (verify if args.verify else build)(args.out)
    except (OSError, ValueError, csv.Error, sqlite3.Error, duckdb.Error) as exc:
        parser.error(str(exc))
