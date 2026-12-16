"""Prepare a new Hub directory from the pinned redistribution-reviewed input only."""

import argparse
import json
import shutil
from pathlib import Path

import duckdb

from .database import RELEASE, Assay, build, digest


def package(source, output):
    if digest(source / "manifest.json") != RELEASE:
        raise ValueError("Not the reviewed AlkaliProtein release")
    output.mkdir(parents=True, exist_ok=False)
    data = output / "data"
    data.mkdir()
    database = output / "properties.duckdb"
    build(database, source)
    with duckdb.connect(str(database), read_only=True) as db:
        if db.execute("""SELECT count(*) FROM evidence WHERE
            redistribution IS DISTINCT FROM 'reviewed' OR partition IS DISTINCT FROM
            'development'""").fetchone()[0]:
            raise ValueError("Non-releasable rows")
        for table, n in [
            ("assays", 28),
            ("evidence", 3522),
            ("site_measurements", 12),
            ("analytical", 4837),
            ("linked_runs", 64),
        ]:
            if db.execute(f"SELECT count(*) FROM {table}").fetchone()[0] != n:
                raise ValueError(f"Unexpected row count in {table}")
            db.table(table).order(
                "group_key" if table == "linked_runs" else "observation_id"
            ).write_parquet(str(data / f"{table}.parquet"))
    (output / "assay.schema.json").write_text(
        json.dumps(Assay.model_json_schema(), indent=2) + "\n"
    )
    shutil.copyfile(Path(__file__).with_name("dataset_card.md"), output / "README.md")
    files = sorted(p for p in output.rglob("*") if p.is_file())
    (output / "SHA256SUMS").write_text(
        "".join(f"{digest(p)}  {p.relative_to(output)}\n" for p in files)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    package(args.source, args.output)
