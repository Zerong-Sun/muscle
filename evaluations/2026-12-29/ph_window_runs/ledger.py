"""Record each task criterion, receipt and cross-study disposition after local review."""

import csv
import hashlib
import json
import re
from collections import defaultdict
from datetime import datetime, timedelta, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CARDS = ROOT / "prd/alkali/ph_window_tasks"
TASKS = "ABCDEFGH"
RESULTS = {
    "A": (
        "数据主表",
        "15 项研究，85 个研究内材料，167 组，3,937 条读数",
        "时间诊断仅用 12 条浓度读数",
    ),
    "B": (
        "三阶段损伤与恢复",
        "9 项来源，337 条阶段记录，7 条动态首末尺寸可比",
        "固定回调定量三联 0，恢复比例不可估",
    ),
    "C": ("碱侧与非抗体", "105 个原碱侧组，5 个新增条件候选", "无新确认亲本，无可比纯蛋白碱侧梯度"),
    "D": (
        "回调后的回收与组成",
        "40 组，38 组成对，质量复核后 37 组",
        "保留各自分母，不能推算原样恢复比例",
    ),
    "E": (
        "辅助库",
        "5 类来源。裂解液 175 个候选，1,198 个相对读数",
        "只作辅助，未授予新的训练权限",
    ),
    "F": ("混合材料", "12 篇，174 个记录位置，另初筛 72 篇", "材料层单列，新增单链标签 0"),
    "G": (
        "实测查询与同材料验证",
        "15 个案例，55 次复核回放，6 个内部点和 8 次时间预测",
        "查询可用。条件插值只用于内部诊断",
    ),
    "H": ("独立评测", "102 个身份条目，2 种迁移拆分，合格独立折 0", "跨亲本和跨研究均不可评估"),
}
EVIDENCE = {
    "A": [
        ("audit.json", "冻结库逐层计数 3942、257、231、157，原快照复算一致"),
        ("coverage.csv", "207 组逐组对齐，酸 62、碱 105、中间 40，两端物理 194、化学 3743"),
        (
            "single_ph.csv|multi_time.csv|audit.json",
            "80 个单点材料，13 个多时长候选。Yan 74 项不新增。剔除主导研究余 119 组 385 条",
        ),
        ("audit.json|schema.md", "5950 个主表与支持表键可追溯，复跑结果一致"),
    ],
    "B": [
        (
            "screening_log.csv|albumin_trajectories.csv",
            "6 项入口和 3 项速率核对，4 种配置、10 条动态处理臂。Hong 图和表分列",
        ),
        ("audit.json|README.md", "11 个速率坐标只核类别。恢复比例边界测试通过"),
        (
            "recovery_pairs.csv|screening_log.csv",
            "195 个复测或候选位置，57 个轨迹编号。无合格三联，独立亲本数待核",
        ),
    ],
    "C": [
        (
            "alkaline_gaps.csv|README.md",
            "原 69 个碱侧材料，14 组 pH 至少为 10，卵清蛋白 8 组、Okuda 6 组。可比梯度 0",
        ),
        ("source_review.csv", "8 项队列及历史资料逐项处置。C02 两项已有 12 和 48 组"),
        (
            "audit.json|alkaline_readouts.csv",
            "16 个时序指标与位点组合。5 个条件仅为候选，材料须另核实",
        ),
    ],
    "D": [
        ("checks.json|return_review.csv", "17 个参照，40 组。组成与回收配对酸侧 24、碱侧 14"),
        (
            "discrepancies.csv|README.md",
            "缺失 2、超百 1、舍入 4。28 组可比单体中 27 组升高，26 组同时回收不足 100%",
        ),
        (
            "panel_links.csv|source_review.csv",
            "14 篇和 2 面板逐项处置。34 项已收录，另 8 项中 3 项重复、5 项缺同程对照",
        ),
    ],
    "E": [
        (
            "filter_counts.csv",
            "1675 个标识，共同参照 227 个和 1660 项，去争议列 1441 项，双肽段口径 175 个和 1198 项",
        ),
        (
            "verified_s4.json|filter_counts.csv",
            "速率 44 个构建键仅 1 个亲本。CamSol 共 51 个位置，42 个组合、44 个量值和 7 个定性位置",
        ),
        (
            "auxiliary_tasks.csv|thermal_endpoints.csv|source_matches.csv",
            "13853 个结构域单点未筛身份。522 组中跨档 108 组，53 个子序列摘要，3 终点单列",
        ),
    ],
    "F": [
        (
            "summary.json|selected_cells.csv",
            "7 篇 78 个原表位置，16 个参照，另 16 酸、46 碱。螺旋 47、溶解 15",
        ),
        ("comparisons.csv|README.md", "220 个比较关系，保留对照、混杂和图读误差"),
        ("screening_log.csv|summary.json", "5 篇扩展 96 项，72 篇完成初筛。转作单链标签 0"),
    ],
    "G": [
        (
            "case_results.csv|observed_windows.csv",
            "15 项均符合预期。示例通过点为 PEM 3.5 和 DENO 3.4、3.5，3.45 未知",
        ),
        (
            "test_window.py|review_replay.csv",
            "35 项自动测试，55 次复核前后状态一致，错误参照和不可用真值已覆盖",
        ),
        (
            "predictions.csv|metrics.csv|time_forward.csv",
            "6 个条件各留出 2 项真值，两种基线按相同请求评估。8 次时间诊断另算",
        ),
    ],
    "H": [
        (
            "identity.csv|checks.json",
            "15 个构型 27 个链标题，仅重链 3 个，双链 12 个，身份仍待实证",
        ),
        (
            "protocol.md|leakage_checks.csv",
            "人工重复和传递关联均检出。两种独立评测均未形成有效折，不据此报零泄漏率",
        ),
        (
            "split_manifest.csv|decision.md",
            "辅助任务不混入。保留共享参照和同材料边界，跨亲本增益不可评估",
        ),
        ("decision.md|sensitivity.csv", "三种用途分别判定，未更改设计模型"),
    ],
}


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t" if path.suffix == ".tsv" else ","))


def save(name, records):
    path = HERE / name
    with path.with_suffix(".new").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, records[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    path.with_suffix(".new").replace(path)


def sources():
    index = defaultdict(set)

    def add(study, scope):
        if study:
            index[study.strip().lower()].add(scope)

    for name, k, scope in [
        ("A/coverage", "study", "A"),
        ("B/screening_log", "study", "B"),
        ("C/source_review", "study", "C"),
        ("D/source_review", "doi", "D扩展"),
        ("F/screening_log", "study", "F"),
    ]:
        for r in rows(HERE / (name + ".csv")):
            add(r[k], scope + ("初筛" if r.get("batch") == "F02" else ""))
    for r in rows(HERE / "E/reference_sources.csv"):
        if r["input"] == "return.csv":
            add(r["doi"], "D原表")
    for r in rows(HERE / "E/overlap.csv"):
        if r["evidence"].startswith("10."):
            add(r["evidence"], "E辅助")
    matches = []
    for key, scopes in sorted(index.items()):
        if key == "10.3390/ph18121846":
            note = "B 图 1A 和图 5A，D 表 1。共用来源，按图表保留，独立研究只计 1 项"
        elif key == "10.1016/j.jpba.2026.117716":
            note = "B-Body 的 34 项已收录，D 仅作交叉核查"
        elif key == "10.3390/ph18040579":
            note = "冻结库重复 3 项。5 项室温读数缺同程对照，隔离"
        elif "A" in scopes and "C" in scopes:
            note = "C 按原记录键关联 A。其他读数只作候选或补充，不能整篇新增"
        elif "F初筛" in scopes:
            note = "只作检索线索，未计入实测"
        elif len(scopes) > 1:
            note = "同来源分开保留，禁止重复计数"
        else:
            note = "保留原层级。来源标识未重叠不能证明受测材料独立"
        matches.append(
            dict(
                study_key=key,
                scopes="|".join(sorted(scopes)),
                n_scopes=len(scopes),
                disposition=note,
            )
        )
    save("source_reconciliation.csv", matches)
    save(
        "routed_leads.csv",
        [
            dict(
                pmcid=r["pmcid"],
                study=r["study"],
                source=r["source"],
                target=r["route"],
                priority=r["verdict"],
                reason=r["reason"],
                status="screened_only",
            )
            for r in rows(HERE / "F/screening_log.csv")
            if r["batch"] == "F02" and r["route"] != "F"
        ],
    )


def freeze():
    owners = {r["编号"]: r["建议负责人"] for r in rows(HERE.parent / "ph_window/workstreams.csv")}
    tasks, checks, files = [], [], []
    for k in TASKS:
        path = HERE / k / "handoff.json"
        h = json.loads(path.read_text())
        assert h["task"] == k and h["status"] == "ready"
        assert set(h["files"]) == set(h["sha256"]) and set(h["local_only"]) <= set(h["files"])
        labels = [
            s[6:] for s in (CARDS / (k + ".md")).read_text().splitlines() if s.startswith("- [ ] ")
        ]
        for i, (label, (refs, result)) in enumerate(zip(labels, EVIDENCE[k], strict=True), 1):
            assert set(refs.split("|")) <= set(h["files"])
            label = re.sub(r"\[([^]]+)\]\([^)]+\)", r"\1", label)
            checks.append(
                dict(
                    task=k,
                    criterion=f"{k}{i:02}",
                    requirement=label,
                    decision="pass",
                    observed=result,
                    evidence=refs,
                )
            )
        title, result, limit = RESULTS[k]
        tasks.append(
            dict(
                task=k,
                owner=owners[k],
                title=title,
                delivered_at=datetime.fromtimestamp(
                    path.stat().st_mtime, timezone(timedelta(hours=8))
                ).isoformat(timespec="seconds"),
                status="accepted",
                criteria=len(labels),
                result=result,
                limitations=limit,
                receipt=k + "/handoff.json",
                receipt_sha256=digest(path),
            )
        )
        for name in sorted(h["files"] + ["handoff.json"]):
            p = path.parent / name
            assert p.parent == path.parent and p.is_file()
            if name != "handoff.json":
                assert digest(p) == h["sha256"][name], p
            data = p.suffix in {".csv", ".tsv"}
            files.append(
                dict(
                    task=k,
                    path=k + "/" + name,
                    sha256=digest(p),
                    scope="local" if name in h["local_only"] else "shared",
                    nrows=len(rows(p)) if data else "",
                    table_name=k.lower() + "_" + p.stem if data else "",
                )
            )
    sources()
    save("task_results.csv", tasks)
    save("acceptance.csv", checks)
    save("artifacts.csv", files)
    save(
        "inputs.csv",
        [
            dict(path=p, sha256=v)
            for p, v in json.loads((HERE / "A/audit.json").read_text())["input_sha256"].items()
            if p.endswith((".sqlite", ".duckdb"))
        ],
    )


if __name__ == "__main__":
    freeze()
