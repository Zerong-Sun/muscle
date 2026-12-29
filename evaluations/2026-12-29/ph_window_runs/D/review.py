"""Local verification. Run from repository root. Never edits an upstream snapshot."""

import argparse
import csv
import hashlib
import json
import math
import sqlite3
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
Q = HERE.parents[1] / "ph_window"
M = Path("outputs/alkali-mac-training")
SRC = M / "optimization-v2/source-review"
FIRST = Path("outputs/properties/v6/documents/20261218/open/PMC12407640/PMC12407640.1.xml")


def read(path, sep=","):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=sep))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def table(path, no):
    obj = ET.parse(path).findall(".//table-wrap")[no - 1]
    return [[" ".join("".join(x.itertext()).split()) for x in tr] for tr in obj.findall(".//tr")]


def check_panel(xml, out):
    with tempfile.TemporaryDirectory() as tmp:
        cmd = [sys.executable, str(Q / "audit_return.py"), tmp, str(xml)]
        result = json.loads(subprocess.check_output(cmd))
        assert read(Path(tmp) / "return.csv") == read(Q / "return.csv")
        assert result == json.loads((Q / "return.json").read_text())
    s = table(FIRST, 3)
    h = table(xml, 1)
    checked = []
    issues = []
    for r in read(Q / "return.csv"):
        first = r["pmcid"] == "PMC12407640"
        line = int(r["tr"]) - 1
        if first:
            x = s[line]
            assert x[0] == r["material"]
            i = 2 if r["exposure_ph"] == "3.5" else 5
            assert x[1] == r["reference_composition_pct"] and x[i] == r["recovery_pct"]
            assert x[i + 1] == (r["post_composition_pct"] or "n.a.")
            original = x[i + 2].replace("−", "-")
            delta = round(float(x[i + 1]) - float(x[1]), 1) if x[i + 1] != "n.a." else None
            assert (delta is not None and float(original) != delta) == (
                r["flag"] == "delta_rounding"
            )
        else:
            x = h[line]
            i = 1 if r["material"] == "PEM" else 3
            assert x[0] == "pH " + r["exposure_ph"]
            assert h[3][i].split()[0] == r["reference_composition_pct"]
            for j, key, sd in [
                (i, "post_composition_pct", "composition_sd"),
                (i + 1, "recovery_pct", "recovery_sd"),
            ]:
                assert x[j] == r[key] + (" (" + r[sd] + ")" if r[sd] else "")
        reason = {
            "above_100": "isolate_recovery_keep_raw",
            "insufficient_recovery": "no_composition",
            "delta_rounding": "preserve_reported_delta",
            "reported": "",
        }[r["flag"]]
        locator = f"{r['pmcid']}/Table{r['table_no']}/tr{line + 1}/cells{i + 1}-{i + 2}"
        row = dict(
            r,
            qc_status="review"
            if r["flag"] == "above_100"
            else "incomplete"
            if not r["post_composition_pct"]
            else "verified",
            qc_reason=reason,
            recovery_usable=int(r["flag"] != "above_100"),
            composition_usable=int(bool(r["post_composition_pct"])),
            source_locator=locator,
        )
        checked.append(row)
        if reason:
            issues.append(
                dict(
                    source_locator=locator,
                    reference_id=r["reference_id"],
                    flag=r["flag"],
                    raw=original if r["flag"] == "delta_rounding" else r["recovery_pct"],
                    recalculated_delta=delta if r["flag"] == "delta_rounding" else "",
                    decision=reason,
                    recovery_usable=row["recovery_usable"],
                    composition_usable=row["composition_usable"],
                )
            )
    paired = [r for r in checked if r["composition_usable"]]
    first_pairs = [r for r in paired if r["pmcid"] == "PMC12407640"]
    higher = [
        r
        for r in first_pairs
        if float(r["post_composition_pct"]) > float(r["reference_composition_pct"])
    ]
    assert len(checked) == len({(r["reference_id"], r["exposure_ph"]) for r in checked}) == 40
    assert len({r["reference_id"] for r in checked}) == 17
    assert [
        len(paired),
        sum(r["recovery_usable"] for r in paired),
        len(higher),
        sum(float(r["recovery_pct"]) < 100 for r in higher),
    ] == [38, 37, 27, 26]
    assert len(issues) == 7
    write(out / "return_review.csv", checked)
    write(out / "discrepancies.csv", issues)
    return result


def numeric(v):
    try:
        return math.isfinite(float(v))
    except ValueError:
        return False


def panel_links(out):
    items = []
    bb = SRC / "bbody-paired-panel"
    for a in read(bb / "sample_arms.tsv", "\t"):
        if a["sample_id"] not in ("FD-5", "FD-6"):
            continue
        for r in read(bb / "assay_readouts.tsv", "\t"):
            if r["axis"] not in ("physical_integrity", "chemical_integrity"):
                continue
            val = r[a["sample_id"]]
            if numeric(val):
                items.append(
                    dict(
                        study=a["study_doi"],
                        arm=a["sample_id"],
                        axis=r["axis"],
                        method=r["assay"],
                        endpoint=r["endpoint_id"],
                        site=r["site_as_reported"],
                        control="FD-1",
                        numeric_control=int(numeric(r["FD-1"])),
                        match="A_group",
                    )
                )
    assert len(items) == 34
    assert sum(r["numeric_control"] for r in items if r["axis"] == "chemical_integrity") == 13
    path = M / "ephod-training/data/training.sqlite"
    db = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
    old = set(
        db.execute("""select a.task_id,a.value,b.exposure_ph,b.exposure_duration_h
      from evidence_views a join frozen_observations b using(observation_id)
      join frozen_constructs c on c.construct_id=a.construct_id
      where a.study_id='10.3390/ph18040579' and c.construct_name='eculizumab originator'""")
    )
    db.close()
    keys = {
        "monomer": "monomer_area",
        "HMW": "high_molecular_weight_area",
        "IgG": "igg_area",
        "LC+HC": "reduced_lc_plus_hc",
    }
    for r in read(SRC / "soliris-eculizumab-celik-2025/matched_readouts.tsv", "\t"):
        if r["stress_pH"]:
            k = keys[r["peak_assignment"]]
            match = (
                k,
                float(r["mean_area_pct"]),
                float(r["stress_pH"]),
                float(r["duration_h"]),
            ) in old
            items.append(
                dict(
                    study="10.3390/ph18040579",
                    arm=r["condition"],
                    axis="physical",
                    method=r["assay"],
                    endpoint=k,
                    site="",
                    control="OR_untreated",
                    numeric_control=1,
                    match="frozen" if match else "RT_not_timed_control",
                )
            )
    assert len(items) == 42 and sum(r["match"] == "frozen" for r in items) == 3
    write(out / "panel_links.csv", items)
    return Counter(r["match"] for r in items)


# Scope decisions are source-level. Table transcription below is separated from the primary 40.
REVIEW = {
    "10150727": ("Fig 1–2", "SAXS/SEC-SAXS", "solution_structure", "尺寸和紧凑度不能代替回收量"),
    "10418478": ("Fig 1a", "SAXS", "secondary_analysis", "复用文献数据，不增加独立样本"),
    "10497874": ("Fig 1A–B and Results", "SEC-HPLC", "composition_only", "原文含上界，无总量分母"),
    "10539359": ("Tables 1–2", "crystallography/MD", "structure_only", "结构与轨迹不作实测恢复"),
    "12006759": (
        "Tables 5–6",
        "SEC-HPLC",
        "process_panel",
        "洗脱液条件不同于收集液 pH，工艺得率单列",
    ),
    "13441358": (
        "Fig 5, Table 5",
        "HMWC",
        "process_confounded",
        "混合速度与设备改变，表 5 为混合效能",
    ),
    "3256859": (
        "aggregation kinetics, SEC",
        "SEC",
        "mixture_kinetics",
        "包含不同全长蛋白和片段混合，未识别独立质量回收",
    ),
    "4582070": ("Figs 3,5,7", "SEC", "graph_only", "柱前史和浓度影响单体损失，未取图上点值"),
    "4968106": ("Fig 3A", "monomer loss", "composition_only", "单体损失百分数不等于总蛋白损失"),
    "6748598": (
        "Table 3B, Fig 4",
        "SE-HPLC / A280",
        "quarantine",
        "表与正文 24 小时损失不一致，列名和图注编号也有差异",
    ),
    "6797627": (
        "Fig 1A",
        "aggregation",
        "aggregate_summary",
        "混合来源 IgG，汇总中位数不能作逐样品读数",
    ),
    "6816434": (
        "Table 1",
        "HMW",
        "stage_candidate",
        "有共同起始物与酸中、回调后占比，规模与混合共变，缺确证链和整体质量",
    ),
    "7077836": ("Fig 2, Tables 1–2", "SEC / DSC", "graph_only", "组分图和热转变表不可替代质量平衡"),
    "7184777": (
        "Fig 1 and Results",
        "HMWS",
        "composition_only",
        "构型比较只有高分子量组分，未见可配对的回收量",
    ),
}


def extend(out, cache):
    sources = []
    for r in read(Path("prd/alkali/ph_window_tasks/inputs/D_sources.csv")):
        p = r["pmcid"]
        loc, method, scope, reason = REVIEW[p[3:]]
        file = cache / (p + (".html" if p == "PMC3256859" else ".xml"))
        raw = file.read_bytes() if file.is_file() else b""
        rights = "check original"
        if raw and file.suffix == ".xml":
            tree = ET.fromstring(raw)
            assert (
                r["doi"]
                == "".join(tree.find(".//article-id[@pub-id-type='doi']").itertext()).lower()
            )
            licence = "".join(tree.find(".//license").itertext())
            rights = "CC BY 4.0" if "licenses/by/4.0" in licence else "restricted: verify original"
        sources.append(
            dict(
                pmcid=p,
                doi=r["doi"],
                locator=loc,
                method=method,
                scope=scope,
                reason=reason,
                source=r["source"],
                terms=rights,
                review_level=(file.suffix[1:] if raw else "public_indexed_sections"),
                sha256=hashlib.sha256(raw).hexdigest() if raw else "",
            )
        )
    assert len(sources) == 14
    for study, label, scope, reason in [
        ("10.1016/j.jpba.2026.117716", "B-Body", "duplicate", "A 已有两组，核对 34 项"),
        ("10.3390/ph18040579", "Çelik", "partial_overlap", "3 项重复，5 项室温记录无同程对照"),
    ]:
        sources.append(
            dict(
                pmcid="",
                doi=study,
                locator="panel_links.csv",
                method=label,
                scope=scope,
                reason=reason,
                source="https://doi.org/" + study,
                terms="local check",
                review_level="local_table",
                sha256="",
            )
        )
    write(out / "source_review.csv", sources)
    rows = []

    def add(p, loc, arm, ph, stage, h, endpoint, y, denom, rel="=", sd="", flag="candidate"):
        rows.append(
            dict(
                study="PMC" + p,
                locator=loc,
                arm=arm,
                phase_ph=ph,
                stage=stage,
                hours=h,
                endpoint=endpoint,
                value=y,
                unit="%",
                denominator=denom,
                relation=rel,
                sd_pp=sd,
                scope=flag,
                primary_eligible=0,
            )
        )

    for x, y, sd in [
        (2.5, 62.47, 2.34),
        (3, 36.20, 1.24),
        (3.5, 32.49, 0.82),
        (3.75, 2.5, ""),
        (4, 2.5, ""),
    ]:
        add(
            "10497874",
            "Results Fig 1A-B",
            "mAb1-IgG4",
            x,
            "after_hold",
            1,
            "aggregates",
            y,
            "SEC area",
            "<" if sd == "" else "=",
            sd,
        )
    a = cache / "PMC12006759.xml"
    for n in (5, 6):
        tb = table(a, n)
        for i, r in enumerate(tb):
            if n == 5 and i:
                arm = "T5-row" + str(i + 1)
                add("12006759", "T5", arm, r[1], "pool", "", "process_yield", r[2], "process input")
                values = [(arm, r[1], "", r[4])]
            elif n == 6 and i >= 2:
                values = [
                    (
                        "T6-shift" if k == 1 else "T6-acid",
                        7.2 if k == 1 else 4.3,
                        [0, 1, 24, 48, 72][i - 2],
                        r[k],
                    )
                    for k in [1, 2]
                    if r[k] != "NA"
                ]
            else:
                continue
            for arm, ph, h, raw in values:
                for ep, y in zip(("main", "HMW", "LMW"), raw.split("/"), strict=True):
                    add(
                        "12006759",
                        f"T{n} tr{i + 1}",
                        arm,
                        ph,
                        "pool" if n == 5 else "hold",
                        h,
                        ep,
                        y,
                        "SEC area",
                        flag="process_only",
                    )
    transcription = HERE / "transcription.csv"
    assert (
        hashlib.sha256(transcription.read_bytes()).hexdigest()
        == "23ad5e3dff9105cc9ce018fb0e70d1d48040e06cae0b659fa15ff1a764013ba3"
    )
    entries = read(transcription)
    assert len(entries) == 27 and sum(r["scope"] == "conflict" for r in entries) == 20
    rows.extend(entries)
    assert len(rows) == 58
    write(out / "extension.csv", rows)
    return Counter(r["study"] for r in rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--out", type=Path, default=HERE)
    a = cli.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    report = dict(
        panel=check_panel(a.cache / "PMC12736099.xml", a.out),
        links=panel_links(a.out),
        extension=extend(a.out, a.cache),
    )
    (a.out / "checks.json").write_text(json.dumps(report, indent=2) + "\n")
