"""Index existing source-review folders. Separate unreviewed search hits by one queue each."""

import csv
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import duckdb
from audit_groups import REV, V10
from inventory import ROOT, read

# Explicit audit notes only for folders examined. A directory is not necessarily one paper.
NOTES = {
    "okuda-fcgriia-p12": "已进条件表。两个材料的浓度时序，温度、缓冲和对照另查",
    "bbody-paired-panel": "已进条件表。两组名义暴露 pH，分开记录物理和化学指标",
    "yan-igg1-ph85-sites": "已去重。与冻结库重合 74 条，含对照",
    "kronsbein-trastuzumab": "与 V10 同研究，按条件归组",
    "dostarlimab-batch1": "与 V10 同源，先核专利和表格对应关系",
    "soliris-eculizumab-celik-2025": "8 个暴露读数中 3 个与冻结库重复，其余需补核条件",
    "nistmab-deamidation": "分开图读与实报数值，按位点及时间配对",
    "zirabev-fda-ph75": "pH 7.5 不进本轮两端统计，保留批次对照",
    "evans-igg4": "原文 8.5 与 8.6 冲突，另核末次时间",
    "decorin-s34a-sec-ph10": "主峰占比有参照，缺绝对质量回收和精确温度",
    "bovine-porcine-lactoglobulin": "结构信号有 pH，缺停留时长",
    "taulier-chalikian-lactoglobulin": "原位多种读数，混合变体，缺停留时长",
    "accardo-whey-intact-signals": "混合体系，记录初始 pH 与共应力",
    "su-ovotransferrin-extraction": "提取得率与纯度，先厘清分母",
    "rituximab-cze-clip": "片段检出，缺断裂比例",
    "ogasawara-hsa": "条带结果保留定性，缺回收标准",
    "ogivri-fda-p9": "批次共用上限不可复制成四个独立百分数",
    "osel-lactoferrin-alkaline": "碱浓度不能直接代入最终 pH，缺积分",
    "vereman-hfbi": "质谱检出与乳化功能分开。缺完整链比例",
}


# Title triage, not confirmation that any numeric data are usable.
REVIEW = {
    "B01 回调与复性": "10058559 1153157 6191964",
    "C01 碱侧与非抗体": "1300999 2094677 322738 477492 498420 3776335",
    "C02 核对本地重复": "13112020 6343770",
    "D01 酸侧物理变化": (
        "10150727 10418478 10497874 12006759 13441358 3256859 "
        "4582070 4968106 6748598 6797627 6816434 7077836 7184777 10539359"
    ),
    "F01 混合物与提取": "13763306 8909572 12870881 6392840 8227346",
}
PRIORITY = {"PMC" + num: task for task, nums in REVIEW.items() for num in nums.split()}


def write(out, name, rows):
    with (out / name).open("x", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def material_index():
    items = defaultdict(list)
    for r in read("groups.csv"):
        if r["partition"] != "middle":
            items[r["study"], r["material"]].append(r)
    for (study, material), rows in sorted(items.items()):
        ph = sorted({float(r["ph"]) for r in rows})
        times = defaultdict(set)
        for r in rows:
            times[r["ph"], r["temperature_c"]].add(float(r["hours"]))
        yield dict(
            study=study,
            material=material,
            ph_count=len(ph),
            ph_grid=" | ".join(str(x) for x in ph),
            groups=len(rows),
            physical_groups=sum(int(r["physical"]) > 0 for r in rows),
            chemical_groups=sum(int(r["chemical"]) > 0 for r in rows),
            max_hours_count_at_same_ph_temp=max(len(t) for t in times.values()),
            study_url="https://doi.org/" + study if study.startswith("10.") else "",
        )


def main(out):
    out.mkdir(exist_ok=True, parents=True)
    materials = list(material_index())
    write(out, "materials.csv", materials)
    print(
        "materials",
        len(materials),
        "multi-time candidates",
        sum(r["max_hours_count_at_same_ph_temp"] > 1 for r in materials),
    )
    folders = []
    for p in sorted(REV.iterdir()):
        if not p.is_dir() or p.name.startswith("."):
            continue
        index = p / "README.md"
        folders.append(
            dict(
                folder=p.name,
                relative_path=os.path.relpath(index if index.exists() else p, ROOT),
                readme=int(index.exists()),
                tsv_files_at_root=len(list(p.glob("*.tsv"))),
                note=NOTES.get(p.name, "未逐条复核"),
            )
        )
    assert not set(NOTES) - {r["folder"] for r in folders}
    write(out, "local_sources.csv", folders)
    db = duckdb.connect(str(V10), read_only=True)
    catalog = db.execute("select lower(doi),pmcid,pmid from v10_catalog").fetchall()
    db.close()
    doi, pmc, med = [set(filter(None, col)) for col in zip(*catalog, strict=True)]
    seen = {"PMC" + r["pmcid"] for r in read("primary/papers.csv")}
    seen.update({"PMC12407640", "PMC12736099", "PMC10025429", "PMC13339084", "PMC12642396"})
    queue = []
    for r in read("leads.csv"):
        if (
            not r["pmcid"]
            or r["doi"] in doi
            or r["pmcid"] in pmc
            or (r["source"] == "MED" and r["identifier"] in med)
        ):
            continue
        t = r["title"].lower()
        if r["pmcid"] in seen:
            task = "已有核查记录"
        elif r["pmcid"] in PRIORITY:
            task = PRIORITY[r["pmcid"]]
        elif re.search(
            "refold|renatur|neutraliz|neutralis|reversib|recovery|ph.jump"
            "|alkalin|alkali|high.ph|basic.ph|low.ph|acidic|acid.induced|acid denatur",
            t,
        ):
            task = "标题初筛暂缓"
        elif "food" in r["topics"]:
            task = "先查混合物"
        else:
            task = "其他待初筛"
        queue.append(dict(queue=task, **r))
    queue.sort(key=lambda r: (r["queue"], r["pmcid"]))
    write(out, "screening.csv", queue)
    print(len(folders), len(NOTES), len(queue), Counter(r["queue"] for r in queue))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
