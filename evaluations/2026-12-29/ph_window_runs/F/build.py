"""Material-level review. Rebuild from selected data without downloading full texts."""

from __future__ import annotations

import argparse
import json
import math
import re
from collections import Counter
from decimal import Decimal
from functools import partial
from pathlib import Path

from collect import AUDIT, HERE, PRIMARY, QUEUE, REVIEW, ROOT, read, write

QUEUE_ROWS = read(QUEUE)
SOURCES = read(HERE / "source_versions.csv")
META = read(HERE / "abstracts.csv")
CELLS = read(HERE / "selected_cells.csv")
DECISIONS = read(HERE / "decisions.tsv", "\t")
BY_LOC = {(r["pmcid"], r["locator"]): r for r in CELLS}
WHEY = REVIEW / "accardo-whey-intact-signals/intact_protein_detection.tsv"
EGG = REVIEW / "su-ovotransferrin-extraction/ph-series.tsv"
W_DOI = "10.1016/j.foodchem.2022.132884"
E_DOI = "10.3390/foods14050905"
RAW = read(PRIMARY / "cells.csv")
F00 = [r for r in RAW if r["pool"] == "food_mix"]
PRIOR = read(AUDIT / "groups.csv")
RCARDS = read(AUDIT / "return.csv")
DECISION_ID = {d["pmcid"]: d for d in DECISIONS}
METADATA = {d["pmcid"]: d for d in META}
READINGS = []
COMPARISONS = []
SEEN = set()

# Each number is the 1-based row index in inputs/F_sources.csv (excluding header).
MATERIAL = {
    1: ("花生蛋白组分", "蛋白粉", "PP", "CD/CONTIN", "2.2, 2.3.3, 2.8"),
    2: (
        "豌豆分离蛋白",
        "分离物",
        "PPI",
        "FTIR/PeakFit",
        "Combination of pH-shifting and High-intensity ultrasound treatment",
    ),
    3: ("葵花籽蛋白", "籽蛋白组分", "SSP", "FTIR/amide I", "Preparation of modified SSP"),
    4: (
        "次级豌豆提取物",
        "湿提取物",
        "Pea",
        "ATR-FTIR/amide I",
        "Treatments on wet pea protein extracts",
    ),
    5: ("马铃薯与蛋清复合物", "1:1 复配物", "PP_EWP", "ATR-FTIR", "4.2, 4.8, 4.15"),
    6: ("甜瓜籽蛋白", "籽蛋白提取物", "MSP", "CD", "Ultrasound-assisted pH-shifting treatment"),
    7: (
        "乳蛋白",
        "乳蛋白组分",
        "milk",
        "gravimetry",
        "Ultrasound-assisted pH-shifting treatment, Eq.1",
    ),
    8: (
        "绿豆分离蛋白与乳清参照",
        "分离物",
        "MBPI",
        "Bradford",
        "Preparation of pHMBPI powder, Eq.1",
    ),
    9: ("大西洋鲑鱼加工残余物", "脱脂残余物", "SPI", "Bradford", "2.6.1–2.6.2, 2.8.1, Eq.3"),
    10: (
        "黄鳍金枪鱼卵与外部参照",
        "鱼卵提取物",
        "RPI",
        "Lowry",
        "Preparation of roe protein isolates, Protein solubility",
    ),
    11: ("油菜籽分离蛋白", "分离物", "CPI", "Biuret", "2.3, 2.6, 3.2"),
    12: ("猪脑蛋白", "组织匀浆", "PPI", "Biuret", "2.3–2.5, 2.8"),
}
DEN = {
    "helix": "该样品拟合的二级结构总量",
    "solids_solubility": "上清干重 / 未离心分散液干重",
    "bradford_soluble": "上清蛋白浓度 / 加入分散液的总蛋白浓度",
    "ans": "相对荧光强度对蛋白浓度的初始斜率",
    "extraction_yield": "表5标 g/100 g，原料、原蛋白两种分母未明确区分",
    "spi_soluble": "pH 9 复溶后上清蛋白浓度 / 初始浓度 C1",
    "roe_soluble": "上清蛋白 / 碱溶后样品总蛋白",
    "cpi_soluble": "上清蛋白浓度 / 分散液总蛋白浓度",
    "brain_soluble": "上清蛋白克数 / 100 g 样品",
    "dry_yield": "回收干物质 / 初始干物质",
    "residual_heme": "分离物单位质量的血红素蛋白量",
    "bpb": "BPB 结合量，相对无蛋白空白",
}
# Original axes in pixels, top-left origin. Positions are manual readings checked
# against values explicitly reported in text. A position never replaces a reported value.
FIG = {
    10: (
        "FSN3-7-412-g003.jpg",
        "fsn3793-fig-0003",
        "6e15d5d0988fe13ce1325b792bdb881a7c2ac6d5fb4efc930ce3aeb2882d731b",
        "709x800",
        "x",
        101,
        694,
        150,
        3,
    ),
    11: (
        "foods-10-01283-g002.jpg",
        "foods-10-01283-f002",
        "1cd03c6cbd7f4f552b6d90f81cf2587485e95579ab2e94e374431ead70297cb8",
        "742x983",
        "y",
        442,
        65,
        40,
        3,
    ),
    12: (
        "foods-11-00695-g001.jpg",
        "foods-11-00695-f001",
        "7aec70327bb0334ad51fb385ab1d542a9a57d7d4bdb74aee8033c37042ce0b37",
        "746x993",
        "y",
        918,
        557,
        16,
        3,
    ),
}


def pm(i):
    return QUEUE_ROWS[i - 1]["pmcid"]


def key(i, loc):
    return pm(i) + ":" + loc


def add(
    i,
    loc,
    *,
    arm,
    role,
    order,
    stage,
    co,
    ref="",
    ph="",
    back="",
    hours="",
    temp="",
    assay="",
    endpoint="helix",
    unit="%",
    method="",
    mat="",
    label="",
    matrix="",
    note="",
    pixel="",
    dim="",
    timing="",
    horizon="",
    side="",
    scope="材料内描述",
):
    default = MATERIAL[i]
    r = BY_LOC.get((pm(i), loc))
    lower = upper = spread = errtype = raw = ""
    if r:
        SEEN.add((pm(i), loc))
        raw = r["raw"]
        origin = r["reporting"]
        value = re.match(r"^[0-9.]+", raw)[0]
        if origin == "table":
            spread = re.search(r"±\s*([\d.]+)", raw)[1]
            errtype = "SD" if i != 5 else "类型未注明"
        else:
            errtype = "正文未报误差数值"
        if r["original_type"]:
            assert r["original_type"] == side
        url = r["source"]
    else:
        _, anchor, _, _, _, zero, last, top, tol = FIG[i]
        assert isinstance(pixel, int)
        v = (pixel - zero) * top / (last - zero)
        err = tol * top / abs(last - zero)
        value = f"{v:.1f}"
        lower = max(0, math.floor((v - err) * 10) / 10)
        upper = math.ceil((v + err) * 10) / 10
        errtype = "读图位置容差，图示统计误差未转录"
        origin = "digitized_interval"
        url = QUEUE_ROWS[i - 1]["source"] + "#" + anchor
    if hours != "" and not timing:
        timing = "作者报告的处理段时长，不含后续分离"
    if hours == "" and not timing:
        timing = "参照未设同等暴露" if role == "reference" else "未核实总时长"
    if i == 12 and endpoint == "brain_soluble" and side == "control":
        assert ph == 7
    READINGS.append(
        dict(
            record_id=key(i, loc),
            batch="F00" if i <= 7 else "F01",
            study=QUEUE_ROWS[i - 1]["doi"],
            pmcid=pm(i),
            material=label or default[0],
            material_id=pm(i) + ":" + (mat or default[2]),
            matrix=matrix or default[1],
            arm=arm,
            role=role,
            direction=side,
            process_order=order,
            exposure_ph=ph,
            return_ph=back,
            assay_ph=assay,
            hours=hours,
            hours_basis=timing,
            thermal_context=temp,
            post_context=horizon,
            stage=stage,
            co_treatment=co,
            reference_id=key(i, ref) if ref else "",
            endpoint=endpoint,
            method=method or default[3],
            denominator=DEN[endpoint],
            raw=raw,
            value=value,
            unit=unit,
            error=spread,
            error_kind=errtype,
            reporting=origin,
            lower=lower,
            upper=upper,
            axis_pixel=pixel,
            figure_series=dim,
            source_locator=loc,
            methods_locator=default[4],
            source=url,
            licence=SOURCES[i - 1]["licence"],
            use_scope=scope,
            single_chain_eligible=0,
            notes=note,
        )
    )


def f00():
    for r in F00:
        i = [x["pmcid"] for x in QUEUE_ROWS].index("PMC" + r["pmcid"]) + 1
        a, b = int(r["tr_1based"]), int(r["cell_1based"])
        loc = f"T1.r{a}.c{b}"
        side = r["type"]
        ctl = side == "control"
        role = "reference" if ctl else "exposed"
        stage = "参照" if ctl else "回调后"

        put = partial(add, i, loc, side=side, role=role, stage=stage)

        if i == 1:
            ph = ["", 1, 2.5, 4, 9, 10.5, 12][b - 2]
            put(
                arm="NPP" if ctl else f"pH{ph}",
                ph=ph,
                back="" if ctl else 7,
                hours="" if ctl else 4,
                temp="" if ctl else "室温",
                order="中性对照" if ctl else "转换→回调→透析→冻干→稀释",
                co="未证实同等后处理" if ctl else "透析、冻干",
                ref="" if ctl else "T1.r2.c2",
                note="中性参照未给精确 pH 或等时处理证据",
            )
        elif i == 2:
            w = [0, 200, 300, 400, 500, 600][a - 3]
            arm = ("C" if ctl else "P") if not w else f"U{w // 100}" + ("" if ctl else "P")
            put(
                arm=arm,
                ph=7 if ctl else 12,
                back="" if ctl else 7,
                co=f"超声 {w} W",
                ref="" if ctl else f"T1.r{a}.c2",
                hours="" if ctl else 1,
                timing="原样仅搅拌 30 min"
                if ctl and not w
                else "超声 10 min，无额外转换"
                if ctl
                else "仅末段搅拌 1 h，前有 10 min 搅拌及可能的 10 min 超声",
                temp="超声时低于 20°C" if ctl and w else "" if ctl else "末段 25°C",
                order=("水化→原样搅拌" if not w else "水化→超声")
                if ctl
                else "水化→转换→搅拌→" + ("超声→" if w else "") + "搅拌→回调",
                horizon="FTIR 前冻干",
                note="原样 pH 7 为缓冲设定值",
            )
        elif i == 3:
            arm = [
                "N-SSP",
                "PS",
                "US150-SSP",
                "US400-SSP",
                "US150-pH12",
                "US400-pH12",
                "US150-pH7",
                "US400-pH7",
            ][a - 2]
            seq = ["未处理", "转换→回调", "超声→转换→回调", "转换→超声→回调", "转换→回调→超声"]
            code = 0 if ctl else 1 if a == 3 else (a - 4) // 2 + 2
            put(
                arm=arm,
                order=seq[code],
                co="无" if a <= 3 else "超声 " + arm[2:5] + " W",
                ph="" if ctl else 12,
                back="" if ctl else 7,
                hours="" if ctl else 4,
                temp="" if ctl else "搅拌 25°C，超声段低于 20°C",
                timing="未处理" if ctl else "pH 12 搅拌 4 h，超声段另计",
                horizon="" if ctl else "回调后搅拌 1 h",
                ref="" if ctl else "T1.r2.c2",
            )
        elif i == 4:
            arm = ["Control", "PS", "HPH", "PS + HPH"][a - 2]
            put(
                arm=arm,
                order="预提取→"
                + ["中和", "转换并加热→中和", "冷却→均质", "转换并加热→中和→冷却→均质"][a - 2]
                + "→冻干",
                co="高压均质" if a >= 4 else "无均质",
                ph="" if ctl else 12,
                back="" if arm == "HPH" else 7,
                hours="" if ctl else 1,
                temp="" if ctl else "转换时 50°C",
                ref="" if ctl else f"T1.r{a - 1}.c2",
                note="仅额外转换，预提取已有酸碱步骤。单独均质组未给终点 pH",
            )
        elif i == 5:
            ph = 7 if ctl else [3, 4, 5, 8, 9, 10][(a - 3) % 6]
            seq = 0 if ctl else (a - 3) // 6 + 1
            code = ["Control", "US-A-pH", "US-P-pH", "US-B-pH"][seq]
            put(
                stage=stage if ctl else "处理后，回调未核实",
                arm=f"{code}_{ph}",
                ph=ph,
                co="超声 600 W",
                order=["中性超声", "转换后超声", "转换中超声", "转换前超声"][seq] + "→冻干",
                temp="仅超声段为 4°C",
                timing="超声 45 min，未明确 pH 停留时间",
                ref="" if ctl else "T1.r2.c3",
                note="同一超声参照在三种时序间共享，表 1 未标 ± 类型",
            )
        elif i == 6:
            ph = [3, 5, 7, 9, 11][(a - 2) // 2]
            us = a % 2 == 1
            put(
                stage="联用处理后，回调未核实" if us and not ctl else stage,
                arm=("U" if us else "") + f"pH{ph}",
                ph=ph,
                co="超声 450 W" if us else "无",
                order=("单独超声" if us else "中性参照")
                if ctl
                else ("调 pH→超声，具体回调次序不明" if us else "调 pH→静置→回调"),
                back=7 if not us and not ctl else "",
                hours=1 if not us and not ctl else "",
                temp="超声冰浴" if us else "" if ctl else "25°C",
                timing="超声 15 min，完整转换时长未明" if us else "",
                ref="" if ctl else ("T1.r7.c2" if us else "T1.r6.c2"),
            )
        elif i == 7:
            k = b - (3 if ctl else 2)
            name = ["MPC", "MCC", "WPI"][k]
            desc = ["乳蛋白浓缩物", "胶束酪蛋白浓缩物", "乳清分离蛋白"][k]
            ph = [7.06, 7.17, 6.28][k] if ctl else a + 5
            put(
                arm=name + ("_Native" if ctl else f"_{ph}"),
                mat=name,
                label=desc,
                matrix="分离物" if k == 2 else "浓缩物",
                ph=ph,
                back="" if ctl else 7,
                hours="" if ctl else 0.5,
                co="无" if ctl else "超声 300 W",
                order="水化原样" if ctl else "水化→转换→超声→回调",
                temp="" if ctl else "超声水浴 30°C，非全程温度",
                timing="" if ctl else "转换后搅拌 30 min，另有 5 min 超声",
                horizon="" if ctl else "回调后室温 1 h",
                endpoint="solids_solubility",
                ref="" if ctl else f"T1.r2.c{k + 3}",
                note="干重比，不是溶解蛋白浓度比",
            )


def f01():
    for kind in ["sol", "ans"]:
        for arm in ["WPI", "MBPI", "pHMBPI"]:
            tr = arm == "pHMBPI"
            add(
                8,
                f"Fig1.text.{kind}.{arm}",
                arm=arm,
                role="exposed" if tr else "reference",
                mat="WPI" if arm == "WPI" else "MBPI",
                label="乳清分离蛋白" if arm == "WPI" else "绿豆分离蛋白",
                order="转换→回调→离心取上清→冻干→复溶" if tr else "原分离物复溶",
                stage="回调后上清再溶解" if tr else "参照",
                side="base" if tr else "control",
                co="离心选相与冻干" if tr else "未匹配",
                ph=12 if tr else "",
                back=7 if tr else "",
                hours=2 if tr else "",
                assay=7,
                endpoint="bradford_soluble" if kind == "sol" else "ans",
                method="Bradford" if kind == "sol" else "ANS",
                unit="%" if kind == "sol" else "原文斜率",
                ref=f"Fig1.text.{kind}.MBPI" if tr else "",
                note="WPI 外部参照，不参与同材料差分。溶解性以正文为准，摘要与正文最高者不一致",
            )
    for n in [2, 3]:
        for j in [5, 8]:
            y = j == 5
            tr = n == 3
            add(
                9,
                f"T{j}.r{n}.c2" if y else f"T{j}.r2.c{n}",
                arm="SPI-USpH" if tr else "SPI-pH",
                role="process" if tr else "comparator",
                order="脱脂→碱溶→"
                + ("超声→" if tr else "")
                + "酸沉 pH 5.5→冻干"
                + ("" if y else "→复溶"),
                stage="沉淀得率" if y else "分离物复溶",
                co="超声 20 min" if tr else "无超声",
                ph=11,
                assay="" if y else 9,
                side="base",
                hours="" if tr else 0.5,
                timing="超声 20 min 与搅拌时长的重叠不清" if tr else "冰上振荡 30 min",
                endpoint="extraction_yield" if y else "spi_soluble",
                method="Table 5" if y else "Bradford",
                unit="g/100 g" if y else "%",
                ref=f"T{j}.r2.c2" if tr else "",
                scope="同一碱处理背景的两种提取流程",
                note="酸沉 pH 不是回调 pH",
            )
    # Fig 3. Source order, from top to bottom on each pH. Named figure axis values
    # are point estimates with digitization intervals; narrative values take precedence.
    arms = ["Hb", "casein", "RPI-4", "RPI-3", "RPI-2", "RPI-1", "FDC"]
    histories = [
        "外部血红蛋白参照",
        "外部酪蛋白参照",
        "碱溶12→酸沉5.5",
        "碱溶12→酸沉4.5",
        "碱溶11→酸沉5.5",
        "碱溶11→酸沉4.5",
        "鱼卵冻干浓缩物",
    ]
    graph = [
        (12, [470, 457, 185, 181, 266, 242, 313]),
        (10, [470, 432, 145, 153, 170, 181, 248]),
        (8, [452, 451, 116, 120, 133, 135, 215]),
        (7, [443, 450, 108, 116, 117, 126, 186]),
        (6, [426, 110, 106, 114, 112, 114, 157]),
        (4, [453, 108, 108, 108, 114, 114, 162]),
        (2, [496, 269, 166, 151, 181, 199, 245]),
        ("", [382, 103, 109, 111, 112, 113, 155]),
    ]
    for ph, xs in graph:
        for j, x in enumerate(xs):
            ctl = ph == ""
            id0 = f"Fig3.native.v{j}"
            loc = id0 if ctl else f"Fig3.pH{ph}.v{j}"
            add(
                10,
                loc,
                arm=arms[j] + ("_native" if ctl else f"_{ph}"),
                role="reference" if ctl else "assay",
                order=histories[j] + ("→未调 pH" if ctl else "→溶解试验调 pH") + "→离心",
                stage="测量条件下的上清",
                co="无单独回调",
                ref="" if ctl else id0,
                ph=ph,
                hours="" if ctl else 0.5,
                temp="" if ctl else "25±2°C 搅拌段",
                assay=ph,
                label=histories[j] if j < 2 else "黄鳍金枪鱼卵 " + arms[j],
                matrix="外部参照" if j < 2 else "浓缩物" if j == 6 else "分离物",
                mat=arms[j],
                endpoint="roe_soluble",
                pixel=x,
                dim=arms[j],
                scope="外部参照单列" if j < 2 else "同试样测量 pH 梯度",
                note="测量 pH 与制备 pH 分开，原样不等同于 pH 7。正文点优先，像素仅作检查",
                side="control" if ctl else "acid" if ph < 7 else "base" if ph > 7 else "neutral",
            )
    for arm, y in zip(["C", "Et", "C12", "Et12"], [334, 267, 83, 89], strict=True):
        tr = arm.endswith("12")
        et = arm.startswith("Et")
        add(
            11,
            "Fig2A." + arm,
            arm=arm,
            role="exposed" if tr else "reference",
            order=("去酚→" if et else "") + "提取→分离物冻干" + ("→二次转换→回调" if tr else ""),
            stage="回调后" if tr else "初始分离物",
            co="去酚" if et else "未去酚",
            ref="Fig2A." + arm[:-2] if tr else "",
            ph=12 if tr else "",
            back=7 if tr else "",
            hours=1 if tr else "",
            temp="室温" if tr else "",
            side="base" if tr else "control",
            horizon="回调后搅拌 1 h" if tr else "",
            endpoint="cpi_soluble",
            pixel=y,
            dim=arm,
            mat="CPI_Et" if et else "CPI_C",
            note="前处理包括碱溶酸沉。图 2A 柱高，正文 58% 为相对改善幅度",
        )
    ys = [
        841,
        834,
        843,
        895,
        896,
        898,
        870,
        846,
        821,
        813,
        818,
        834,
        800,
        799,
        748,
        641,
        630,
        611,
        670,
        748,
    ]
    ph_grid = [1, 2, 3, 4, 4.5, 5, 5.5, 6, 6.5, 7, 8, 9, 9.5, 10, 10.5, 11, 11.5, 12, 13, 14]
    for ph, y in zip(ph_grid, ys, strict=True):
        add(
            12,
            f"Fig1b.pH{ph}",
            arm=f"H_{ph}",
            role="internal_anchor" if ph == 7 else "assay",
            order="匀浆→调 pH→离心",
            stage="上清",
            co="相同分离流程",
            ph=ph,
            assay=ph,
            endpoint="brain_soluble",
            unit="g/100 g",
            mat="homogenate",
            ref="" if ph == 7 else "Fig1b.pH7",
            side="neutral" if ph == 7 else "base" if ph > 7 else "acid",
            pixel=y,
            dim=str(ph),
            note="pH 7 是本次选定的曲线内基准，不是作者未处理对照",
        )
    for row, endpoint, unit, method in [
        (3, "dry_yield", "%", "干物质比"),
        (8, "residual_heme", "mg/g", "残余血红素蛋白分析"),
        (14, "bpb", "μg", "BPB 结合"),
    ]:
        for col in (2, 3):
            add(
                12,
                f"T2.r{row}.c{col}",
                arm="Acid-PPI" if col == 2 else "Alk-PPI",
                role="comparator" if col == 2 else "process",
                ph=2 if col == 2 else 12,
                side="acid" if col == 2 else "base",
                order="匀浆→调 pH→离心→过滤→pH 5 沉淀→再离心取沉淀",
                stage="分离后未熟化",
                co="共用沉淀流程",
                hours="0.166667",
                timing="调 pH 时搅拌 10 min",
                assay=6 if row == 14 else "",
                method=method,
                endpoint=endpoint,
                unit=unit,
                ref="" if col == 2 else f"T2.r{row}.c2",
                matrix="分离物",
                note="酸制与碱制材料比较，无零时点。沉淀 pH 不作回调处理",
            )


def compare():
    m = {r["record_id"]: r for r in READINGS}

    def pair(r, ref, tag, detail, primary=True):
        assert r["endpoint"] == ref["endpoint"] and r["material_id"] == ref["material_id"]
        assert r["unit"] == ref["unit"] and r["denominator"] == ref["denominator"]
        delta = ""
        # Do not compute an apparent pH effect from a confounded comparison.
        if tag in ("ph_matched", "co_only", "route_matched"):
            delta = str(Decimal(str(r["value"])) - Decimal(str(ref["value"])))
        COMPARISONS.append(
            dict(
                study=r["study"],
                material_id=r["material_id"],
                endpoint=r["endpoint"],
                treatment_id=r["record_id"],
                reference_id=ref["record_id"],
                primary=int(primary),
                kind=tag,
                varying_and_limits=detail,
                delta=delta,
                delta_unit="百分点" if r["unit"] == "%" else r["unit"],
                digitized=int("digitized_interval" in (r["reporting"], ref["reporting"])),
                use_scope="G 同材料描述性比较" if tag == "ph_matched" else "仅材料或流程证据",
                transfer="C 核外部参照身份" if r["matrix"] == "外部参照" else "F",
                independent_replicate=0,
            )
        )

    for r in READINGS:
        if not r["reference_id"]:
            continue
        ref = m[r["reference_id"]]
        i = [s["pmcid"] for s in QUEUE_ROWS].index(r["pmcid"]) + 1
        tag, detail = {
            1: ("unclear", "中性参照的等时后处理不详"),
            2: ("unclear", "同功率。搅拌时间与回调流程未完全匹配"),
            3: ("joint", "pH 转换与超声共同变化")
            if r["arm"] != "PS"
            else ("unclear", "原样未明确等时搅拌"),
            4: ("joint", "同均质背景，碱处理与热处理并行"),
            5: ("unclear", "中性参照无转换时序，完整时程未报"),
            6: ("unclear", "同超声类别，原样或联用组的回调及等时信息不足"),
            7: ("joint", "碱处理、超声及搅拌时程随组别同时改变"),
            8: ("joint", "pH 转换伴随去除不溶物及冻干"),
            9: ("unclear", "超声与总时长可能共同变化，初始 pH 相同"),
            10: ("unclear", "未调 pH 的参照实际 pH 和搅拌背景不详"),
            11: ("unclear", "去酚背景匹配，回调后等时对照待核"),
            12: ("ph_matched", "匀浆内相同流程，相对 pH 7 的描述性差异")
            if r["endpoint"] == "brain_soluble"
            else ("route_matched", "不同 pH 提取后的沉淀比较，仅解释工艺结果"),
        }[i]
        pair(r, ref, tag, detail)
        arm = r["arm"]
        other = ""
        if i == 1 and arm != "pH1":
            other = "T1.r2.c3"
        if i == 5 and r["exposure_ph"] != 3:
            other = f"T1.r{3 + 6 * ['US-A-pH', 'US-P-pH', 'US-B-pH'].index(arm.split('_')[0])}.c3"
        if i == 6 and r["co_treatment"] == "无" and r["exposure_ph"] != 3:
            other = "T1.r2.c2"
        if i == 7 and r["exposure_ph"] != 8:
            other = "T1.r3.c" + r["source_locator"].split(".c")[1]
        if i == 10 and r["exposure_ph"] != 7:
            other = "Fig3.pH7.v" + r["source_locator"].split(".v")[1]
        if other:
            q = m[key(i, other)]
            assert (
                q["co_treatment"] == r["co_treatment"] and q["process_order"] == r["process_order"]
            )
            pair(r, q, "ph_matched", "同流程内不同 pH 的描述性差异，非独立重复或净因果效应", False)
        if i == 3 and arm.endswith("-SSP"):
            pair(r, m[key(i, "T1.r3.c2")], "co_only", "相同转换前增加超声步骤", False)
        if i == 3 and arm.endswith("-pH7"):
            pair(r, m[key(i, "T1.r3.c2")], "co_only", "相同回调后增加超声步骤", False)


def screen():
    details = []
    counts = Counter(r["pmcid"] for r in READINGS)
    notes = [
        "中性样品是否等时透析、冻干不明",
        "超声功率可匹配，原样搅拌时长不同",
        "超声在转换前、中、后三个阶段，持续条件需区分",
        "提取已有 pH 变化，额外转换伴加热，不单独归因",
        "表 1 有合并单元格，按真实行列索引。超声参照只计一次",
        "独立转换明确回调，联用组回调和总时程待核",
        "干重比，三种材料各用各自的未经处理参照",
        "图 1 旁正文给溶解性和 ANS 斜率。摘要与正文排序不同。排除微生物读数及模拟结构",
        "表 5 得率分母待核。表 8 为 pH 9 重溶的可溶性。其余营养或功能指标不计",
        "图 3 有五种鱼卵材料、两种外部参照。优先采用正文点，其余保留读图区间。制备和测量 pH 分列",
        "图 2A 柱高。原文 58% 是去酚引起的相对变化，不能作为该柱值。SDS-PAGE 仅定性",
        "图 1b 的 20 个上清点与表 2 三类提取产物指标分开。图中的 g/100 g 不等于蛋白回收率",
    ]
    for idx, r in enumerate(QUEUE_ROWS, 1):
        k = r["pmcid"]
        if idx <= 12:
            meta = SOURCES[idx - 1]
            assert meta["pmcid"] == k and meta["doi"] == r["doi"]
            label = MATERIAL[idx][0]
            depth = "原表与方法" if idx <= 7 else "全文、图表，XML 无独立补充块"
            verdict = "原表复核" if idx <= 7 else "扩展录入"
            reason = notes[idx - 1]
            route = "C 核两种外部参照身份" if idx == 10 else "F"
        else:
            meta = METADATA.get(k, {"licence": "未核"})
            if k != "PMC2488336":
                assert meta["doi"] == r["doi"]
            entry = DECISION_ID[k]
            label = entry["matrix"]
            verdict = {"priority": "优先复核", "defer": "暂缓", "exclude": "排除"}[entry["route"]]
            reason = entry["reason"]
            route = entry["focus"] or "F"
            depth = "题名与摘要相关句初筛" if int(meta.get("abstract_chars", 0)) > 0 else "题名初筛"
            if k in ("PMC11043870", "PMC280220"):
                depth = "题名初筛，无摘要命中句"
        details.append(
            dict(
                batch=r["batch"],
                pmcid=k,
                study=r["doi"],
                title=r["title"],
                source=r["source"],
                material=label,
                review_depth=depth,
                licence=meta["licence"],
                verdict=verdict,
                reason=reason,
                rows=counts[k],
                route=route,
                linkage="DOI 与 PMCID 核重。跨文同名材料的批次未认同",
            )
        )
    for p, k, doi, tag, src_guide in [
        (
            WHEY,
            "商用乳清原料",
            W_DOI,
            "15 个条件，三温区同 pH 7 参照，整链检出与胶条带未定量",
            "Accardo et al.",
        ),
        (
            EGG,
            "加热卵清提取物",
            E_DOI,
            "5 个提取条件和 1 个独立功能参照。得率与纯度为图读，铁结合为功能，纯度峰表述与图冲突",
            "Su et al.",
        ),
    ]:
        details.append(
            dict(
                batch="local",
                pmcid="",
                study=doi,
                title=src_guide,
                source="https://doi.org/" + doi,
                material=k,
                review_depth="本地说明和原转录 TSV",
                licence="本轮未核原刊许可",
                verdict="另列不计新增",
                reason=tag,
                rows=0,
                route="F",
                linkage=str(p.relative_to(ROOT)),
            )
        )
    return details


def verify(log, db_check=False):
    f0 = [r for r in READINGS if r["batch"] == "F00"]
    f1 = [r for r in READINGS if r["batch"] == "F01"]
    assert len({r["record_id"] for r in READINGS}) == len(READINGS)
    assert len({r["study"] for r in log}) == len(log) == 86
    assert len({r["pmcid"] for r in QUEUE_ROWS}) == 84
    assert set(DECISION_ID) == {r["pmcid"] for r in QUEUE_ROWS[12:]}
    assert len(F00) == len(f0) == 78 and SEEN == set(BY_LOC) and len(SEEN) == len(CELLS)
    assert Counter(r["direction"] for r in f0) == {"control": 16, "acid": 16, "base": 46}
    assert Counter(r["endpoint"] for r in f0 if r["direction"] != "control") == {
        "helix": 47,
        "solids_solubility": 15,
    }
    assert all(r["raw"] and r["error"] for r in f0)
    for r in f0:
        assert r["value"] and r["denominator"] and r["unit"] == "%"
    assert len(f1) == 96 and len(set(r["study"] for r in f1)) == 5
    assert Counter(r["reporting"] for r in f1) == {
        "text": 13,
        "table": 10,
        "digitized_interval": 73,
    }
    assert all(
        r["value"] != ""
        and r["unit"]
        and r["source"]
        and r["source_locator"]
        and r["material_id"]
        and r["single_chain_eligible"] == 0
        for r in READINGS
    )
    by_id = {r["record_id"]: r for r in READINGS}
    for r in f1:
        if r["reporting"] == "digitized_interval":
            assert r["lower"] <= float(r["value"]) <= r["upper"] and not r["raw"]
        if r["reporting"] == "text" and r["pmcid"] == pm(10):
            xx = r["axis_pixel"]
            assert abs(150 * (xx - 101) / 593 - float(r["value"])) < 1.25
    for r in COMPARISONS:
        v, w = (by_id[r[k]] for k in ("treatment_id", "reference_id"))
        assert v != w
        if r["kind"] in ("joint", "unclear"):
            assert not r["delta"]
        if r["kind"] == "ph_matched":
            assert v["exposure_ph"] != w["exposure_ph"] and v["co_treatment"] == w["co_treatment"]
            assert v["hours"] == w["hours"] and v["stage"] == w["stage"]
        if r["kind"] == "co_only":
            assert v["exposure_ph"] == w["exposure_ph"]
    assert len({(r["treatment_id"], r["reference_id"]) for r in COMPARISONS}) == len(COMPARISONS)
    assert {r["record_id"] for r in READINGS if r["reference_id"]} == {
        r["treatment_id"] for r in COMPARISONS if r["primary"]
    }
    assert len(read(WHEY, "\t")) == 15 and len(read(EGG, "\t")) == 6
    refs = {r["study"] for r in log}
    pmids = {r["pmcid"] for r in QUEUE_ROWS}
    assert not refs.intersection(r["study"].lower() for r in PRIOR)
    assert not pmids.intersection(r["pmcid"] for r in RCARDS)
    if db_check:
        import duckdb

        with duckdb.connect(
            str(ROOT / "outputs/properties/v10/local/properties.duckdb"), read_only=True
        ) as db:
            catalog = db.execute("select pmcid,lower(doi) from v10_catalog").fetchall()
            assert not any(p in pmids or d in refs for p, d in catalog)
    return dict(
        source_rows=len(log),
        F00=dict(
            papers=7,
            rows=len(f0),
            by_direction=dict(Counter(r["direction"] for r in f0)),
            nonreference_by_endpoint=dict(
                Counter(r["endpoint"] for r in f0 if r["direction"] != "control")
            ),
            unknown_error_type=sum(r["error_kind"] == "类型未注明" for r in f0),
        ),
        F01=dict(
            papers=5,
            rows=len(f1),
            evidence=dict(Counter(r["reporting"] for r in f1)),
            by_role=dict(Counter(r["role"] for r in f1)),
            by_source=dict(Counter(r["pmcid"] for r in f1)),
        ),
        F02=dict(
            count=72,
            decisions=dict(Counter(r["verdict"] for r in log if r["batch"] == "F02")),
            by_route=dict(Counter(r["route"] for r in log if r["batch"] == "F02")),
            values_added=0,
        ),
        local_only=dict(records=2, whey_conditions=15, ovotransferrin_entries=6, values_added=0),
        readings=len(READINGS),
        material_ids=len({r["material_id"] for r in READINGS}),
        comparison_count=len(COMPARISONS),
        primary=sum(r["primary"] for r in COMPARISONS),
        comparison_types=dict(Counter(r["kind"] for r in COMPARISONS)),
        single_chain_labels=0,
        status="verified",
    )


def figures():
    return [
        dict(
            pmcid=pm(i),
            image=f"https://pmc-oa-opendata.s3.amazonaws.com/{pm(i)}.1/{v[0]}",
            sha256=v[2],
            size_px=v[3],
            axis=v[4],
            zero_px=v[5],
            high_px=v[6],
            high_value=v[7],
            tolerance_px=v[8],
        )
        for i, v in FIG.items()
    ]


def generate(db_check=False):
    READINGS.clear()
    COMPARISONS.clear()
    SEEN.clear()
    f00()
    f01()
    compare()
    screening = screen()
    stats = verify(screening, db_check)
    files = {
        "mixtures.csv": READINGS,
        "comparisons.csv": COMPARISONS,
        "screening_log.csv": screening,
        "figure_axes.csv": figures(),
    }
    return files, stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--check-v10", action="store_true")
    args = parser.parse_args()
    files, stats = generate(args.check_v10)
    if args.out:
        args.out.mkdir(exist_ok=True, parents=True)
        for f, records in files.items():
            write(args.out / f, records)
        with (args.out / "summary.json").open("x") as h:
            print(json.dumps(stats, ensure_ascii=False, indent=2), file=h)
    else:
        for f, records in files.items():
            actual = read(HERE / f)
            assert actual == [{k: str(v) for k, v in r.items()} for r in records], f
        assert stats == json.loads((HERE / "summary.json").read_text())
    print(json.dumps(stats, ensure_ascii=False))


if __name__ == "__main__":
    main()
