"""Prepare a new Hub directory from the pinned redistribution-reviewed input only."""

import argparse
import json
import shutil
from pathlib import Path

import duckdb

from .database import RELEASE, Assay, build, digest


def package(source, output, thermal=None, catalog=None):
    if catalog and not thermal:
        raise ValueError("v0.4 requires the v0.3 input")
    if digest(source / "manifest.json") != RELEASE:
        raise ValueError("Not the reviewed AlkaliProtein release")
    output.mkdir(parents=True, exist_ok=False)
    data = output / "data"
    data.mkdir()
    database = output / "properties.duckdb"
    build(database, source)
    if thermal:
        from .thermal import load

        with duckdb.connect(str(database)) as db:
            load(db, thermal)
            if catalog:
                from .catalog import extend

                extend(db, catalog)
                for name in ("stability", "literature_readouts", "multi_ph"):
                    db.table(name).write_parquet(str(data / f"{name}.parquet"))
            db.table("thermal").write_parquet(str(data / "thermal.parquet"))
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
    if thermal:
        path = output / "README.md"
        path.write_text(
            path.read_text().replace(
                "---\n\n# Muscle Properties · v0.2.0",
                """- config_name: thermal
  data_files:
  - split: inventory
    path: data/thermal.parquet
---

# Muscle Properties · v0.3.0

热转变独立任务 thermal 来自 [RosettaCommons FireProtDB2](https://huggingface.co/datasets/RosettaCommons/FireProtDB2/tree/2b198600cdaa759bb32caf211d091cf255b4bf94)
的 mutation_dtm 子集，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
转换序列哈希并标注状态。
请同时引用 [FireProtDB 2.0](https://academic.oup.com/nar/article/54/D1/D409/8329105) 和对应 PMID。
4,870 行中 4,768 行符合回测口径，按 status 和 split 分区，禁止随机拆分。
ΔTm 与处理后残活分开评估。GitHub 复核和其他本地配对资料未上传。""",
            )
        )
    if catalog:
        path = output / "README.md"
        configs = "".join(
            f"- config_name: {name}\n  data_files:\n  - split: inventory\n"
            f"    path: data/{name}.parquet\n"
            for name in ("stability", "literature_readouts", "multi_ph")
        )
        card = path.read_text().replace(
            "---\n\n# Muscle Properties · v0.3.0",
            configs
            + "---\n\n# Muscle Properties · v0.4.0\n\n"
            + Path(__file__).with_name("catalog_card.md").read_text(),
        )
        path.write_text(card)
    files = sorted(p for p in output.rglob("*") if p.is_file())
    (output / "SHA256SUMS").write_text(
        "".join(f"{digest(p)}  {p.relative_to(output)}\n" for p in files)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--thermal", type=Path)
    parser.add_argument("--catalog", type=Path)
    args = parser.parse_args()
    package(args.source, args.output, args.thermal, args.catalog)
