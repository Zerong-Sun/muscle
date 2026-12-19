"""Build a read-only retrospective reanalysis from pinned local snapshots."""

import csv
import importlib
import json
import math
import platform
import sqlite3
import sys
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

import audit_alkali_evidence as legacy
import build_aggregation_review as previous
import dry_benchmark
import dry_budget
import dry_evidence_registry
import dry_replay
import duckdb
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
BASE = OUT / "alkaliprotein"
DEST = BASE / "dry-program-2026-12-13"
PROTOCOL = ROOT / "prd/alkali/dry_program_protocol_2026-12-13.md"
OLD = BASE / "aggregation-review-2026-12-13/review.json"
LEGACY = BASE / "review-2026-12-13/evidence.json"
LOCKS = {
    PROTOCOL: "b9ce83406bac59a547c16092e116a3c2e0973af44168d0909f80d52edd3a4da8",
    OLD: "0ed0268769f73bcee2ade9a689bd5d0a2a5c8250c5e3142b4f62a4ef366feb68",
    LEGACY: "5824b6f775475f12826dc327acbf2ba9161eb9e4322106ab6786543dc43b6ad0",
}
MODULES = (
    "replay",
    "mechanism_review",
    "site_metrics",
    "reference_check",
    "time_screen",
    "structure_review",
    "model_review",
    "benchmark",
    "source_controls",
    "uncertainty",
    "limits",
)
STAGES = [
    ("配对回放", "7,8", "replay", "核对同折错误交集与方向、差值命中", "不能估计未来正确率"),
    (
        "机制贡献",
        "1",
        "mechanism_review,site_metrics",
        "逐项删除、匹配、并列、删一与阈值扫描",
        "缺两项实测条件支持，不能识别通用权重",
    ),
    (
        "证据库",
        "2,7",
        "evidence_registry,reference_check,time_screen",
        "跨表、来源年、公开资料与关联排除核对",
        "零新增独立主端点盲测",
    ),
    (
        "结构与序列",
        "3,4",
        "structure_review,source_controls",
        "同覆盖比较、结构来源、报告模式对照",
        "与来源混杂，缺同链双来源对照",
    ),
    (
        "历史模型基准",
        "5,7,10",
        "model_review,benchmark",
        "多端点与留出拆分，重算误差和排名",
        "两种接口没有配对实测",
    ),
    (
        "可信度与下界",
        "6,8",
        "uncertainty,limits",
        "组重抽样、真值界、覆盖与误差下界",
        "无前瞻校准，不能保证覆盖",
    ),
    ("统计预算", "9", "simulation", "统计情景、误报、共同偏差与多重比较", "仅在模拟假设下成立"),
    (
        "复核交付",
        "10",
        "verification",
        "固定输入、独立复算、双库回读、测试与研究稿",
        "仅限历史快照，非前瞻验证",
    ),
]
digest = previous.digest
encoded = previous.encoded


def load(path):
    return json.loads(path.read_text())


def frozen():
    if any(digest(p) != sha for p, sha in LOCKS.items()):
        raise ValueError("Snapshot or plan has changed")
    old = load(OLD)
    if previous.inputs() != old["code_hashes"]:
        raise ValueError("Prior audit source changed")
    previous.validate(old)
    for name, mod in (
        ("public_endpoints", previous.reviewed),
        ("frozen", previous.frozen),
        ("structure", previous.modalities),
        ("limits", previous.limits),
        ("ch1_folds", previous.ch1),
    ):
        dry_replay._compare(json.loads(encoded(mod.run_audit(OUT))), old[name])
    return old


def stages():
    return [
        dict(
            stage=i,
            title=row[0],
            directions=row[1],
            sections=row[2],
            review=row[3],
            limit_note=row[4],
        )
        for i, row in enumerate(STAGES, 1)
    ]


def validate(d, old):
    if set(d) != {*MODULES, "simulation", "evidence_registry", "historical", "article_checks"}:
        raise ValueError("Incomplete sections")
    if d["article_checks"] != {
        r["pmc"]: r["article_xml_sha256"] for r in d["reference_check"]["sources"]
    }:
        raise ValueError("Prior online article receipt mismatch")
    if (
        d["time_screen"]["external_after_exclusion"]["retained"]
        != d["evidence_registry"]["independence"]["after_group_exclusion"]["observations"]
    ):
        raise ValueError("Evidence screen disagreement")
    if (
        d["mechanism_review"]["release_manifest_sha256"]
        != old["binding"]["release_manifest_sha256"]
    ):
        raise ValueError("Different panel release")
    matched = d["benchmark"]["methods"]

    def eq(x, y):
        return math.isclose(x, y, abs_tol=1e-10, rel_tol=0)

    for weight in ("study", "group"):
        main = d["model_review"]["enzyme"][weight + "_macro_mae_pp"]
        for key in set(matched) & set(main):
            if not eq(matched[key][weight + "_interval_mae"], main[key]):
                raise ValueError("Model archive disagreement")
        for k, m in (("conditions", "condition_baseline"), ("esm35m", "esm35_baseline")):
            v = d["source_controls"]["controls"][m][weight + "_macro_pp"]
            if not eq(v, main[k]):
                raise ValueError("Control mismatch")
    if not eq(
        d["uncertainty"]["overall"]["models"]["esm35"]["point_only_pp"],
        matched["esm35m"]["point_mae"],
    ):
        raise ValueError("Point labels disagree")
    axis = d["replay"]["enzyme_same_exposure"]
    if axis["all_pairs"] != axis["excluded_overlap"] + axis["distinct_direction"] or len(
        axis["models"]
    ) != len(matched):
        raise ValueError("Pair count mismatch")
    registry = d["evidence_registry"]["pairs"][d["model_review"]["enzyme"]["endpoint"]]
    if (registry["resolved"], registry["pairs"]) != (axis["distinct_direction"], axis["all_pairs"]):
        raise ValueError("Independent pair enumeration failed")
    sim = d["simulation"]
    keys = {(r["scenario"], r["n"], r["repeats"]) for r in sim["grid"]}
    if len(keys) != len(sim["grid"]) or len(keys) != 126 or sim["trials_per_cell"] < 5000:
        raise ValueError("Incomplete simulation")
    for r in sim["grid"]:
        if r["readings"] != 2 * r["n"] * r["repeats"] or not eq(
            1,
            sum(r[k + "_than_comparator"] for k in ("better", "worse")) + r["equal_to_comparator"],
        ):
            raise ValueError("Simulation denominator")
        if not eq(r["mc_se"] ** 2, r["detection"] * (1 - r["detection"]) / sim["trials_per_cell"]):
            raise ValueError("Simulation uncertainty")
    for row in sim["null"]:
        if not eq(1 - (1 - row["exact_single"]) ** 5, row["exact_any_five"]):
            raise ValueError("Multiplicity mismatch")
    if d["uncertainty"]["calibration"]["radius_pp"] is not None or any(
        d["model_review"]["model_outputs"][k]["eligible_for_paired_test"]
        for k in ("ProteinMPNN", "MaskRGNN")
    ):
        raise ValueError("Unsupported performance statement")


def csv_table(path, rows):
    head = list(rows[0])
    with path.open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=head)
        w.writeheader()
        for rec in rows:
            if rec.keys() != rows[0].keys():
                raise ValueError("Mismatched columns")
            w.writerow(rec)


def check_registry(path, d):
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        if db.execute("pragma integrity_check").fetchall() != [("ok",)]:
            raise ValueError("Index integrity check")
        if db.execute("select count(*),count(distinct record_key) from evidence").fetchone() != (
            7780,
            4006,
        ):
            raise ValueError("Registry membership")
        if db.execute("select count(*) from external_checks").fetchone() != (64,):
            raise ValueError("External checks")
        for k, n in db.execute("select archive,count(*) from evidence group by 1"):
            if d["archives"][k]["observations"] != n:
                raise ValueError("Evidence readback disagreement")
        if {k: json.loads(v) for k, v in db.execute("select * from summary")} != d:
            raise ValueError("Evidence summary mismatch")


def database(folder, tables, d):
    path = folder / "benchmark.duckdb"
    with duckdb.connect(str(path)) as db:
        db.execute("set threads=1")
        for name, rows in tables.items():
            file = folder / (name + ".csv")
            csv_table(file, rows)
            db.execute(
                f"create table {name} as select * from "
                "read_csv(?,header=true,sample_size=-1,all_varchar=true)",
                [str(file)],
            )
            for col in rows[0]:
                val = next((r[col] for r in rows if r[col] is not None), None)
                if isinstance(val, (float, int)):
                    typ = "BIGINT" if isinstance(val, int) else "DOUBLE"
                    db.execute(f'alter table {name} alter column "{col}" type {typ}')
        db.execute("create unique index bench_key on benchmark(panel,task,split,model,metric)")
        db.execute("create table reports(section varchar primary key, body varchar not null)")
        db.executemany("insert into reports values (?,?)", [(k, encoded(v)) for k, v in d.items()])
    with duckdb.connect(str(path), read_only=True) as db:
        if {k: json.loads(v) for k, v in db.execute("select * from reports").fetchall()} != d:
            raise ValueError("Report readback")
        for name, rows in tables.items():
            cursor = db.execute(f"select * from {name} order by rowid")
            head = [f[0] for f in cursor.description]
            for row, rec in zip(rows, cursor.fetchall(), strict=True):
                for k, x in zip(head, rec, strict=True):
                    a = row[k]
                    if (
                        isinstance(a, float)
                        and x is not None
                        and math.isclose(a, x, abs_tol=1e-12, rel_tol=0)
                    ):
                        continue
                    if a != x and not (a == "" and x is None):
                        raise ValueError(f"Mismatch {name}.{k} {a} {x}")
        sql = """select count(*) from benchmark
               where (estimate is null)<>(unavailable_reason is not null)
               or (estimate is not null and (n<=0 or not isfinite(estimate)))"""
        if db.execute(sql).fetchone()[0]:
            raise ValueError("NA semantics")


def compute(folder):
    old = frozen()
    hist = load(LEGACY)
    old_a = "alkali-score-panel/als/index.html"
    old_l = "alkaliprotein/affinity-ligands/summary.json"
    for key in (old_a, old_l):
        if digest(OUT / key) != hist["sha256"][key]:
            raise ValueError("Prior ligand source changed")
    dry_replay._compare(legacy.archived_a(OUT / old_a), hist["protein_a"])
    dry_replay._compare(legacy.within_domain(load(OUT / old_l)["protein_l"]), hist["protein_l"])
    d = {
        "historical": {
            key: old[key] for key in ("public_endpoints", "ch1_folds", "frozen", "limits")
        }
        | {key: hist[key] for key in ("protein_l", "protein_a")},
        "article_checks": load(DEST / "article_checks.json"),
    }
    d["evidence_registry"] = dry_evidence_registry.build_registry(OUT, folder / "evidence.sqlite")
    for key in MODULES:
        print("Auditing", key, flush=True)
        d[key] = importlib.import_module("dry_" + key).run_audit(OUT)
    d["simulation"] = dry_budget.run_audit()
    d = json.loads(encoded(d))
    validate(d, old)
    tables = {
        "benchmark": dry_benchmark.rows(d, old),
        "sensitivity": dry_benchmark.sensitivity(d),
        "budget": d["simulation"]["grid"],
        "stages": stages(),
        "multiplicity": d["simulation"]["null"],
        "nuisance": d["simulation"]["shared_nuisance"],
    }
    for k, v in d.items():
        (folder / (k + ".json")).write_text(encoded(v))
    database(folder, tables, d)
    check_registry(folder / "evidence.sqlite", d["evidence_registry"])
    info = {
        "schema": "alkaliprotein.dry-review.1",
        "scope": "retrospective_only",
        "artifacts": {k + ".json": digest(folder / (k + ".json")) for k in d},
        "prior_code": old["code_hashes"]
        | {"audit_alkali_evidence.py": digest(Path(legacy.__file__))},
        "ligand_archives": {p: hist["sha256"][p] for p in (old_a, old_l)},
        "inputs": {str(k.relative_to(ROOT)): v for k, v in LOCKS.items()},
        "analysis_code": {
            p.name: digest(p) for p in sorted([*HERE.glob("dry_*.py"), Path(__file__)])
        },
        "environment": {
            "python": sys.version.split()[0],
            "platform": platform.system(),
            "numpy": np.__version__,
            "duckdb": duckdb.__version__,
            "sqlite": sqlite3.sqlite_version,
        },
        "tables": {k: len(v) for k, v in tables.items()},
        "directions": 10,
        "stages": 8,
        "index_memberships": 7780,
        "unique_record_keys": 4006,
        "registry_integrity": "ok",
        "duckdb_readback": "ok",
        "prior_recomputed": ["public_endpoints", "frozen", "structure", "limits", "ch1_folds"],
    }
    (folder / "verification.json").write_text(encoded(info))
    return info


def main():
    DEST.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=DEST) as temp:
        folder = Path(temp)
        info = compute(folder)
        for path in sorted(folder.iterdir()):
            if (DEST / path.name).is_symlink():
                raise ValueError("Unexpected symlink")
            path.replace(DEST / path.name)
    print(info["tables"])


if __name__ == "__main__":
    main()
