"""Offline regeneration of B tables from audited coordinates and public data excerpts."""

import csv
import hashlib
import json
from collections import Counter
from datetime import date
from pathlib import Path

HOME = Path(__file__).resolve().parent
ROOT = HOME.parents[3]
SNAP = HOME.parents[1] / "ph_window"
QUEUE = ROOT / "prd/alkali/ph_window_tasks/inputs/B_sources.csv"
DATE = "2026-12-29"
STAGES = []
PAIRS = []
SOURCES = []
INPUTS = {}


def read(path):
    INPUTS[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(name, rows):
    assert rows
    with (HOME / name).open("w", encoding="utf-8-sig", newline="") as f:
        cols = list(dict.fromkeys(k for row in rows for k in row))
        writer = csv.DictWriter(f, cols, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def src(source, code, author, access, terms, checked, conclusion, url2=""):
    row = dict(
        source_id=code,
        batch=source["batch"],
        study=source["doi"],
        pmcid=source["pmcid"],
        pmid=source["pmid"],
        author=author,
        source=source["source"],
        other_url=url2,
        checked=checked,
        access=access,
        terms=terms,
        decision=conclusion,
        as_of=DATE,
    )
    SOURCES.append(row)
    return row["study"]


def track(
    code,
    tid,
    material,
    arm,
    endpoint,
    method,
    denom,
    unit,
    context,
    ref="",
    ep="",
    rt="",
    hours="",
    fraction="",
    temp="",
    parent="",
    sample="",
    time_basis="",
    relation="",
    url="",
):
    source = next(r for r in SOURCES if r["source_id"] == code)
    return dict(
        trajectory_id=tid,
        source_id=code,
        study=source["study"],
        material=material,
        parent_label=parent,
        arm=arm,
        exposure_ph=ep,
        ph_relation=relation or ("=" if ep != "" else ""),
        hours=hours,
        return_ph=rt,
        exposure_temp_c=temp,
        endpoint=endpoint,
        method=method,
        denominator=denom,
        unit=unit,
        reference_id=ref,
        matrix=fraction,
        sample_link=sample,
        time_basis=time_basis,
        condition_note=context,
        chain_verified="unverified",
        source_url=url or source["source"],
    )


def stage(
    t,
    role,
    loc,
    kind,
    note,
    *,
    delay="",
    value="",
    error="",
    uncertainty="",
    reading="",
    clock="",
    ph="",
    marker="",
    limit="",
    **extra,
):
    i = f"B{len(STAGES) + 1:04d}"
    rec = dict(
        record_id=i,
        **t,
        stage=role,
        post_delay_h=delay,
        elapsed_min=clock,
        reported_ph=ph,
        value=value,
        read_error=error,
        error_type=uncertainty,
        reading=reading,
        kind=kind,
        time_or_assembly_flag=marker,
        limit_of_detection=limit,
        limit_note="" if limit else "未核实适用的检测下限",
        source_locator=loc,
        note=note,
        **extra,
    )
    STAGES.append(rec)
    return i


def pair(t, status, reason, calc, b="", d="", r="", *, delay="", context_ref="", marker=""):
    n = len(PAIRS) + 1
    PAIRS.append(
        dict(
            pair_id=f"P{n:03d}",
            trajectory_id=t["trajectory_id"],
            study=t["study"],
            material=t["material"],
            arm=t["arm"],
            endpoint=t["endpoint"],
            reference_id=t["reference_id"],
            post_delay_h=delay,
            baseline_id=b,
            during_id=d,
            returned_id=r,
            context_id=context_ref,
            chain_evidence=t["chain_verified"],
            aliquot=t["sample_link"],
            status=status,
            missing="|".join(
                k for k, v in (("baseline", b), ("during", d), ("return", r)) if not v
            ),
            strict_eligible=0,
            fixed_ph_numeric_triplet=0,
            allowed=calc,
            recovery_fraction="",
            note=reason,
            flag=marker,
        )
    )


def figure_readings():
    """Load private audit notes and validate each one against its source image."""
    needed = ("figure_readings.csv", "figures.csv")
    absent = [name for name in needed if not (HOME / name).is_file()]
    if absent:
        raise FileNotFoundError("完整复算需要本地核查文件 " + ", ".join(absent))
    figures = {(r["pmcid"], r["figure"]): r for r in read(HOME / "figures.csv")}
    assert len(figures) == 8
    readings = read(HOME / "figure_readings.csv")
    assert Counter(r["source_id"] for r in readings) == dict(THAW=24, HONG=30, CASE=9)
    assert sum(bool(r["estimated_value"]) for r in readings) == 60
    for row in readings:
        src = next(x for x in SOURCES if x["source_id"] == row["source_id"])
        num = row["source_locator"].split(";")[0].split()[1].rstrip("A")
        assert src["study"] == row["study"]
        img = figures[src["pmcid"], num]
        assert img["sha256"] == row["image_sha256"]
        if row["estimated_value"]:
            assert 0 <= int(row["pixel_x"]) < int(img["width"])
            assert 0 <= int(row["pixel_y"]) < int(img["height"])
        else:
            assert row["reading"] and row["source_id"] == "THAW"
    return {sid: [r for r in readings if r["source_id"] == sid] for sid in ("THAW", "HONG", "CASE")}


def digitized(t, row, *, delay="", **kwargs):
    assert t["trajectory_id"] == row["trajectory_id"] and t["unit"] == row["unit"]
    x, y, zero, px = [int(row[k]) for k in ("pixel_x", "pixel_y", "y0", "px_tolerance")]
    scale = float(row["units_per_pixel"])
    value = round((zero - y) * scale, int(row["decimals"]))
    assert value == float(row["estimated_value"])
    return stage(
        t,
        row["stage"],
        row["source_locator"],
        "figure_estimate",
        row["note"],
        delay=delay,
        value=value,
        error=round(px * scale, 4),
        uncertainty="pixel_reading_tolerance_not_SD",
        pixel_x=x,
        pixel_y=y,
        y0=zero,
        units_per_pixel=scale,
        px_tolerance=px,
        **kwargs,
    )


def hong(rows):
    for m, num, ep, delays in [("PEM", 1, 3.3, (0, 6, 12)), ("DENO", 5, 3.2, (0, 24))]:
        ref = "Hong-" + m + "-nohold"
        url = (
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/#pharmaceuticals-18-01846-f00"
            + str(num)
        )
        ctrl = {}
        # The eluate reference is measured at matching post-neutralization delays, not in acid.
        labels = ["control", "mannitol", "sorbitol", "trehalose", "sucrose", "nohold"]
        for idx in [5, 0, 1, 2, 3, 4]:
            arm = labels[idx]
            c = idx == 5
            notes = "未酸孵育参照" if c else "无辅料" if idx == 0 else "10% w/v"
            t = track(
                "HONG",
                f"Hong-{m}-{arm}",
                m,
                arm,
                "soluble_aggregate_area_pct",
                "SEC-HPLC",
                "回调、离心后上清的总峰面积",
                "%",
                notes,
                ref,
                "" if c else ep,
                5.5,
                "" if c else 1,
                "离心后上清",
                parent=m,
                sample="同批洗脱液等分到各配方，复测分装关系未明",
                time_basis="回调后时间。图中 T0 是这一过程的即时读数，不是表 1 的 T0 分母",
                url=url,
            )
            for delay in delays:
                locator = f"Fig {num}A; bar group {idx + 1}; {delay} h"
                (row,) = [r for r in rows if r["source_locator"] == locator]
                assert (
                    row["material"] == m and row["arm"] == arm and int(row["post_delay_h"]) == delay
                )
                assert row["exposure_ph"] == str(t["exposure_ph"]) and row["return_ph"] == str(
                    t["return_ph"]
                )
                point = digitized(t, row, delay=delay)
                if c:
                    ctrl[delay] = point
                else:
                    pair(
                        t,
                        "post_return_series",
                        "无原位读数，未孵育洗脱液为另组参照，不能代作同配方原样。",
                        "同一配方回调后组成随时间变化",
                        r=point,
                        delay=delay,
                        context_ref=ctrl[delay],
                    )


def albumin():
    rows = read(HOME / "albumin_data.csv")
    zen = "https://doi.org/10.5281/zenodo.13169259"
    anchors = {}

    def common(r, endpoint="Rg", unit="nm"):
        prep, arm = r["configuration"], r["arm"]
        material = "BSA" if prep == "BfT5" else "HSA"
        basic = arm.endswith("_stock")
        return track(
            "DEL",
            arm,
            material,
            arm,
            endpoint,
            "SAXS Guinier" if endpoint == "Rg" else "SAXS Kratky",
            "半径，非比例" if endpoint == "Rg" else "该轨迹 Kratky 和的最大值，非同配方原液值",
            unit,
            "四个原液参照" if basic else "连续变化 pH。离线对时，非定时阶跃",
            prep + "_stock" if endpoint == "Rg" else arm + "_max",
            fraction="原液曾离心",
            temp=25,
            parent=material,
            sample="原液为匹配配置参照，动态读数在同臂，逐份分样未核实",
            time_basis="原液的文件时间字段不作反应时长" if basic else "混合后分钟，非回调后时长",
            url=zen,
        )

    for row in rows:
        if row["arm"].endswith("_stock"):
            anchors[row["configuration"]] = stage(
                common(row),
                "baseline",
                row["source_file"] + " data line 2 cols 1,4,5",
                "source_table",
                "原液独立于动态时钟。原文件时间列 1800 只在摘录保留。",
                value=row["rg_nm"],
                ph=row["ph"],
                error=row["rg_error_nm"],
                uncertainty="Guinier RgErr",
            )
    summary = []
    dynamic = sorted({r["arm"] for r in rows if r["kratky_over_max"]})
    for arm in dynamic:
        data = [r for r in rows if r["arm"] == arm]
        first = data[0]
        conf = first["configuration"]
        b = anchors[conf]
        baseline = next(x for x in STAGES if x["record_id"] == b)
        tr = common(first)
        sig = common(first, "Kratky_ratio", "ratio")
        d = None
        for j, row in enumerate(data):
            if "source_commented" in row["flag"]:
                continue
            role = "first_acid_read" if j == 0 else "moving_ph"
            flag = row["flag"]
            suffix = " data line " + str(row["data_row"])
            rg = stage(
                tr,
                role,
                row["source_file"] + suffix + " cols 1,2,4,5",
                "source_table",
                "最早已观测酸点不等于投入瞬间。pH 按作者文件记录。",
                clock=row["clock_min"],
                ph=row["ph"],
                value=row["rg_nm"],
                error=row["rg_error_nm"],
                uncertainty="Guinier RgErr",
                marker=flag,
            )
            stage(
                sig,
                role,
                row["source_file"].replace("_SAXSanalysis", "_KratkySumFit") + suffix + " col 5",
                "source_table",
                "归一化上限使用整条时序，不可作为前向预测特征。",
                clock=row["clock_min"],
                ph=row["ph"],
                value=row["kratky_over_max"],
                marker=flag,
            )
            if not d:
                d = rg
                continue
            pair(
                tr,
                "continuous_rg_hold" if flag else "continuous_rg",
                "原液、首帧、复测同法。pH 连续变化，未回到原液条件，尺寸变化不能换算为恢复比例。",
                "保留但隔离" if flag else "尺寸差值 nm",
                b,
                d,
                rg,
                marker=flag,
            )
            PAIRS[-1].update(
                elapsed_min=row["clock_min"],
                moving_ph=row["ph"],
                d_minus_b=round(float(first["rg_nm"]) - float(baseline["value"]), 6),
                r_minus_d=round(float(row["rg_nm"]) - float(first["rg_nm"]), 6) if not flag else "",
                physical_unit="nm",
                same_scale_dynamic=int(not flag),
                is_last_recorded=int(j == len(data) - 1),
            )
        last = data[-1]
        summary.append(
            dict(
                trajectory_id=arm,
                configuration=conf,
                source_stock_id=b,
                first_id=d,
                last_id=rg,
                source_file=first["source_file"],
                si="Table S2; Fig 4a-c" if arm == "HdT5_NAA50mM" else "Table S2; Fig S3",
                stock_ph=baseline["reported_ph"],
                stock_rg_nm=baseline["value"],
                first_ph=first["ph"],
                first_clock_min=first["clock_min"],
                first_rg_nm=first["rg_nm"],
                last_ph=last["ph"],
                last_clock_min=last["clock_min"],
                last_rg_nm=last["rg_nm"],
                rows_including_commented=len(data),
                released_frames=sum(not x["flag"] for x in data),
                comment_lines=sum("source_commented" in x["flag"] for x in data),
                flagged_not_commented=sum(
                    bool(x["flag"]) and "source_commented" not in x["flag"] for x in data
                ),
                last_flag=last["flag"],
                last_minus_first_nm=PAIRS[-1]["r_minus_d"],
            )
        )
    save("albumin_trajectories.csv", summary)
    # Spectroscopy is a different instrument series, not a continuation of SAXS.
    t = track(
        "DEL",
        "HdT5_NAA20mM_FL",
        "HSA",
        "HdT5_NAA20mM_FL",
        "emission_peak",
        "intrinsic fluorescence",
        "峰位，无百分比分母",
        "nm",
        "连续 pH 轨迹，另一次光谱读数",
        "HSA-FL-stock",
        fraction="原液曾离心",
        temp=25,
        parent="HSA",
        sample="相同测法，原液谱作外参照",
        time_basis="混合后分钟，非回调后时长",
        url=zen,
    )
    fb = stage(
        t,
        "baseline",
        "Fig 3a; native stock and text",
        "reported_rounded",
        "原文取整，未给与动态表同精度的误差。",
        value=340,
    )
    fd = None
    for row in rows:
        if row["lambda_nm"]:
            this = stage(
                t,
                "first_acid_read" if fd is None else "moving_ph",
                row["source_file"] + " data line " + str(row["data_row"]) + " cols 1,3,6",
                "source_table",
                "绘图脚本对峰位用 ±0.5 nm。缺 pH 的时点不补值。",
                clock=row["clock_min"],
                ph=row["ph"],
                value=row["lambda_nm"],
                error=0.5,
                uncertainty="author_plot_bar_not_SD",
                marker=row["flag"],
            )
            if fd is None:
                fd = this
                firstval = float(row["lambda_nm"])
                continue
            pair(
                t,
                "continuous_fluorescence",
                "峰位未必越高越好，初始值取整且未提供同等噪声界。无固定回调时刻。",
                "峰位差值 nm",
                fb,
                fd,
                this,
                marker=row["flag"],
            )
            PAIRS[-1].update(
                elapsed_min=row["clock_min"],
                moving_ph=row["ph"],
                d_minus_b=round(firstval - 340, 3),
                r_minus_d=round(float(row["lambda_nm"]) - firstval, 3),
                physical_unit="nm",
                same_scale_dynamic=int(bool(row["ph"])),
                is_last_recorded=int(row["clock_min"] == "45"),
            )


def skamris():
    for ig in ["IgG1", "IgG2", "IgG4"]:
        ref = f"SK-{ig}-native"
        base = track(
            "SK",
            ref,
            ig,
            "control",
            "monomer_peak_area",
            "SE-HPLC",
            "各自总色谱曲线面积",
            "%",
            "原文图注设为零时刻的未应力对照",
            ref,
            sample="同一研究内亚类级分组，分样未核实",
        )
        bid = stage(
            base,
            "baseline",
            "Fig 2 control; Fig 3a zero hour",
            "caption_only",
            "未核实精确峰面积，未以 100 代填。",
            ph=6.5,
        )
        for h in (2, 5, 24):
            t = track(
                "SK",
                f"SK-{ig}-{h}h",
                ig,
                "acid_" + str(h) + "h",
                "monomer_peak_area",
                "SE-HPLC",
                "各自总色谱曲线面积，不同分装的绝对回收未知",
                "%",
                "图注有时间与相对峰面积定义，未核实原始数值。",
                ref,
                3.3,
                6.5,
                h,
                sample="同研究同亚类分组，原始分装及过滤待核实",
                time_basis="图 2 说明为回调后 10 min 与 1.5 h",
            )
            aid = stage(
                t, "acidic_sample", "Fig 2a; Fig 3a", "caption_only", "酸处理样品，不保证原位检测。"
            )
            for delay, tag in ((10 / 60, "10 min"), (1.5, "1.5 h")):
                rid = stage(
                    t,
                    "post_return",
                    "Fig 2b; Fig 3b; " + tag,
                    "caption_only",
                    "保留论文图注时钟，缺可审计原值与误差。",
                    delay=delay,
                )
                pair(
                    t,
                    "reported_design_only",
                    "公开图注能对齐三阶段设计，峰面积归一到各自色谱。"
                    "未能核准图 3 每个点的读数、原始分装和分离损失。",
                    "仅限文献追补索引",
                    bid,
                    aid,
                    rid,
                    delay=delay,
                )


def casein(rows):
    t = track(
        "CASE",
        "Casein-single-particle",
        "casein microparticle",
        "Fig2",
        "normalized_area",
        "microscopy / ImageJ",
        "原图归一化面积",
        "ratio",
        "同一微粒连续三个循环。标称碱浴与酸浴，不是恒定样品 pH。",
        "CASE-single",
        11,
        1,
        fraction="复合酪蛋白微粒",
        sample="同一微粒连续跟踪",
        time_basis="自图示观测开始的秒数。灰区按原文排除。",
    )
    for cyc in range(1, 4):
        points = [r for r in rows if int(r["cycle"]) == cyc]
        assert [r["stage"] for r in points] == ["cycle_start", "swollen", "acid_shrunk"]
        refs = []
        for row in points:
            x = int(row["pixel_x"])
            sx = float(row["time_s_per_pixel"])
            err = int(row["time_px_tolerance"])
            refs.append(
                digitized(
                    t,
                    row,
                    clock=round((x - int(row["time_zero_px"])) * sx / 60, 3),
                    time_px_tolerance=err,
                    time_error_s=round(err * sx, 2),
                    cycle=cyc,
                )
            )
        pair(
            t,
            "material_cycle",
            "循环缩小由另一种极端介质触发，非回到起始条件。归一化面积不是单链构象。",
            "同一微粒表型变化",
            *refs,
            marker=f"cycle {cyc}",
        )
        PAIRS[-1]["r_minus_d"] = round(
            (int(points[1]["pixel_y"]) - int(points[2]["pixel_y"]))
            * float(points[1]["units_per_pixel"]),
            3,
        )
        PAIRS[-1]["physical_unit"] = "ratio"


def ovalbumin():
    b = track(
        "OA",
        "OA-native",
        "hen OA",
        "native",
        "OA form",
        "textual classification",
        "状态分类，无百分比分母",
        "category",
        "原始状态",
        "OA-native",
        parent="hen OA",
    )
    loc = "Further observations on formation and stability of OAR"
    bid = stage(b, "baseline", loc, "qualitative", "原文给出的原样状态", reading="OAN")
    for k, ep, rt, rel, result in [
        ("base", 10.8, 7.4, "=", "OAR detected"),
        ("acid", 2, "", "<", "OAR not detected"),
    ]:
        t = track(
            "OA",
            "OA-" + k,
            "hen OA",
            k,
            "OA form",
            "textual classification",
            "状态分类，无百分比分母",
            "category",
            "回滴后定性判断",
            "OA-native",
            ep,
            rt,
            5 / 60,
            temp=25,
            parent="hen OA",
            sample="同名材料，分装与复测间隔未报告",
            relation=rel,
        )
        rid = stage(
            t,
            "post_return",
            loc,
            "qualitative",
            "OAR 为改变后状态，未检出 OAR 不能证明恢复原样。酸侧未独立给出回滴终点。",
            reading=result,
        )
        pair(
            t,
            "two_stage_qualitative",
            "无相同酸碱臂内的原位定量。表 1 是盐酸胍体系，不能借作酸碱读数。",
            "原状态及回滴后类别",
            b=bid,
            r=rid,
        )


def thaw(rows):
    # These are independent process contrasts, not stages of a single aliquot.
    for row in rows:
        name = row["material"]
        t = track(
            "THAW",
            row["trajectory_id"],
            name,
            row["arm"],
            row["endpoint"],
            "SEC 280 nm",
            "过滤后聚集峰。绝对分母未独立核实",
            row["unit"],
            "冻结、解冻和调液顺序共同变化。pH 按图注或所加缓冲液标称值。",
            "Kent-" + name + "-study",
            row["exposure_ph"],
            row["return_ph"],
            fraction="0.45 µm 过滤后",
            sample="并行处理，无同一分装原位读数",
            time_basis="过滤后立即检测，未给精确延时",
        )
        if row["reading"]:
            rid = stage(
                t,
                row["stage"],
                row["source_locator"],
                "qualitative",
                row["note"],
                reading=row["reading"],
            )
        else:
            rid = digitized(t, row)
        pair(
            t,
            "process_only",
            "冻融与调液时序相混，未给同一样品暴露中与原始基线。",
            "仅流程相关结果",
            r=rid,
        )


def rates(cells):
    for r in cells:
        pmc = r["pmcid"]
        j = int(r["tr_1based"])
        c = int(r["cell_1based"])
        ident = f"PMC{pmc}_T{r['table']}_R{j}_C{c}"
        m = "stopped-flow fluorescence" if pmc == "4067146" else "stopped-flow CD"
        ep = 2.5 if pmc == "4067146" and j == 11 else 2.0 if pmc == "2827033" and j == 14 else 2.2
        t = track(
            "R" + pmc,
            ident,
            "apomyoglobin",
            ident,
            r["endpoint"],
            m,
            "时间倒数，非百分比",
            "s^-1",
            "同一骨架，含共享野生型。坐标仅用于核查分类。",
            "apoMb",
            ep,
            6,
            parent="apoMb",
            sample="同一亲本，不能作为独立家族",
        )
        stage(
            t,
            "rate_only",
            ident,
            "coordinate_checked",
            "已对原表核验速率类别，按任务限定不将其转录为恢复比例。",
        )


def source_rows():
    sk, al, hg, ca, oa, th = read(QUEUE)
    assert [r["pmid"] for r in (sk, al, hg, ca, oa, th)] == [
        "26563206",
        "39359130",
        "41471335",
        "36985085",
        "6882395",
        "30345143",
    ]
    src(
        sk,
        "SK",
        "Skamris et al.",
        "出版商预览和作者图注。未获可复核的完整峰面积表或原始图读数。",
        "publisher copyright; check terms",
        "Figs 1–3",
        "SE-HPLC 设计索引。不能按图注补数值。",
        "https://www.researchgate.net/figure/SE-HPLC-results-for-three-IgG-subclasses-after-acidification-a-and-neutralization-b_fig2_283739949",
    )
    src(
        al,
        "DEL",
        "Del Giudice et al.",
        "已核原文、补充材料和公开绘图表。",
        "paper CC BY 3.0; Zenodo CC BY 4.0",
        "Figs 3–5; S2 table; Figs S3–S4; DataInPlots.zip",
        "连续 pH 与时间变化，独立原液参照。区分多点数据和轨迹数量。",
        "https://doi.org/10.5281/zenodo.13169259",
    )
    src(
        hg,
        "HONG",
        "Hong et al.",
        "原文、方法、原图",
        "CC BY 4.0",
        "Figs 1A, 5A; methods SEC",
        "回调后可溶聚集比例。表 1 不重复收录。",
    )
    src(
        ca,
        "CASE",
        "Gebhardt et al.",
        "原文与图",
        "CC BY 4.0",
        "Fig 2; Fig 3 and Table 1 as exclusions",
        "同一微粒三轮循环。剔除模拟量。",
    )
    src(
        oa,
        "OA",
        "Klausner et al.",
        "原刊 PDF 全文",
        "check publisher terms",
        "Further observations on formation and stability of OAR; Table 1",
        "两种回滴结果仅定性。排除盐酸胍黏度表。",
        "https://portlandpress.com/biochemj/article-pdf/212/3/801/580185/bj2120801.pdf",
    )
    src(
        th,
        "THAW",
        "Kent et al.",
        "原文、原图和方法",
        "CC BY-NC-ND 4.0; internal review only",
        "Figs 1–5; methods 2.2–2.3",
        "冻融和 pH 耦合的流程读数，不合并不同图中的条件。",
    )
    papers = [r for r in read(SNAP / "primary/papers.csv") if r["pool"] == "acid_refolding"]
    for row in papers:
        p = row["pmcid"]
        source = dict(
            batch="rate_control",
            doi=row["doi"],
            pmcid="PMC" + p,
            pmid={"2827033": "20043917", "3143293": "21640124", "4067146": "24857522"}[p],
            source=row["source"],
        )
        src(
            source,
            "R" + p,
            {
                "2827033": "Nishimura et al.",
                "3143293": "Nishimura et al.",
                "4067146": "Aoto et al.",
            }[p],
            "本地原文 XML 与坐标表核对",
            "PMC TDM" if p != "4067146" else "PMC terms unspecified",
            row["table"],
            "速率类别反例，未作为比例测量。",
            row["xml"],
        )


def fraction(b, d, r, noise, *, same_basis, high_good):
    if None in (b, d, r, noise) or not same_basis or not high_good or noise <= 0 or b - d <= noise:
        return "", ""
    ratio = (r - d) / (b - d)
    return ratio, "review" if not 0 <= ratio <= 1 else ""


def main():
    STAGES.clear()
    PAIRS.clear()
    SOURCES.clear()
    INPUTS.clear()
    source_rows()
    assert len(set(r["study"] for r in SOURCES)) == len(SOURCES) == 9
    leads = [
        r
        for r in read(SNAP / "leads.csv")
        if r["identifier"] in {"39359130", "26563206"} and r["source"] == "MED"
    ]
    assert sorted(r["doi"] for r in leads) == sorted(s["study"] for s in SOURCES[:2])
    screen = [r for r in read(SNAP / "screening.csv") if r["queue"].startswith("B01")]
    assert sorted(r["doi"] for r in screen) == sorted(s["study"] for s in SOURCES[3:6])
    ret = [r for r in read(SNAP / "return.csv") if r["pmcid"] == "PMC12736099"]
    assert len(ret) == 10 and all(
        r["table_no"] == "1" and r["reference_kind"] == "T0_immediate_neutralization" for r in ret
    )
    ar = SNAP / "audit_return.py"
    INPUTS[str(ar.relative_to(ROOT))] = hashlib.sha256(ar.read_bytes()).hexdigest()
    cells = [r for r in read(SNAP / "primary/cells.csv") if r["pool"] == "acid_refolding"]
    assert Counter((r["pmcid"], r["table"]) for r in cells) == {
        ("2827033", "1"): 3,
        ("3143293", "1"): 3,
        ("4067146", "2"): 5,
    }
    readings = figure_readings()
    skamris()
    albumin()
    hong(readings["HONG"])
    casein(readings["CASE"])
    ovalbumin()
    thaw(readings["THAW"])
    rates(cells)
    by_id = {r["record_id"]: r for r in STAGES}
    assert (
        len(by_id) == len(STAGES) == 337 and len({p["pair_id"] for p in PAIRS}) == len(PAIRS) == 195
    )
    assert all(r["read_error"] > 0 for r in STAGES if r["kind"] == "figure_estimate")
    assert all(
        r["value"] == ""
        for r in STAGES
        if r["kind"] in ("caption_only", "coordinate_checked", "qualitative")
    )
    figures = {(r["pmcid"], r["figure"]): r for r in read(HOME / "figures.csv")}
    assert len(figures) == 8
    for r in STAGES:
        if r["kind"] == "figure_estimate":
            sid = next(q["pmcid"] for q in SOURCES if q["source_id"] == r["source_id"])
            loc = r["source_locator"].split(";")[0].split()[1].rstrip("A")
            img = figures[sid, loc]
            r["image_url"] = img["url"]
            assert 0 <= r["pixel_x"] < int(img["width"]) and 0 <= r["pixel_y"] < int(img["height"])
    for p in PAIRS:
        coords = [by_id.get(p[key]) for key in ("baseline_id", "during_id", "returned_id")]
        p["quant_gaps"] = "|".join(
            label
            for label, r in zip(("baseline", "during", "return"), coords, strict=True)
            if not r or r["value"] == ""
        )
        for key in ("baseline_id", "during_id", "returned_id", "context_id"):
            if p[key]:
                q = by_id[p[key]]
                assert (
                    q["study"] == p["study"]
                    and q["endpoint"] == p["endpoint"]
                    and q["material"] == p["material"]
                )
                if key != "context_id":
                    assert q["trajectory_id"] in (p["trajectory_id"], p["reference_id"])
                else:
                    assert (
                        q["trajectory_id"] == p["reference_id"]
                        and p["post_delay_h"] == q["post_delay_h"]
                    )
        if p.get("same_scale_dynamic"):
            assert not p["quant_gaps"] and p["moving_ph"] and not p["flag"]
            assert len({(q["method"], q["unit"], q["denominator"]) for q in coords}) == 1
            assert float(coords[1]["elapsed_min"]) < float(coords[2]["elapsed_min"])
        # No arm in this review had both a verified, fixed-condition contrast and a
        # validated high-is-good noise threshold. Missing fields stay missing.
        args = [float(r["value"]) if r and r["value"] != "" else None for r in coords]
        p["recovery_fraction"], p["fraction_review"] = fraction(
            *args, None, same_basis=bool(p["fixed_ph_numeric_triplet"]), high_good=False
        )
    assert all(p["recovery_fraction"] == "" for p in PAIRS)
    for d, noise, same, high in [
        (None, 1, True, True),
        (90, 1, False, True),
        (99.9, 1, True, True),
        (100, 1, True, True),
        (90, None, True, True),
        (90, 1, True, False),
    ]:
        assert fraction(100, d, 95, noise, same_basis=same, high_good=high) == ("", "")
    for r, num in [(85, -0.5), (95, 0.5), (105, 1.5)]:
        assert fraction(100, 90, r, 1, same_basis=True, high_good=True) == (
            num,
            "review" if r != 95 else "",
        )
    arms = read(HOME / "albumin_trajectories.csv")
    assert len(arms) == 10 and len({r["source_stock_id"] for r in arms}) == 4
    assert [
        sum(int(r[k]) for r in arms)
        for k in (
            "rows_including_commented",
            "comment_lines",
            "flagged_not_commented",
            "released_frames",
        )
    ] == [92, 1, 20, 71]
    assert sum(not r["last_flag"] for r in arms) == 7
    assert sum(p.get("same_scale_dynamic", 0) for p in PAIRS) == 86
    assert sum(p.get("same_scale_dynamic", 0) * p.get("is_last_recorded", 0) for p in PAIRS) == 7
    assert Counter(p["flag"] for p in PAIRS if p["status"] == "continuous_rg_hold") == {
        "offline_ph_after_10min": 19,
        "possible_bubble_window": 1,
    }
    hist = Counter(p["status"] for p in PAIRS)
    assert hist == dict(
        post_return_series=25,
        continuous_rg=61,
        continuous_rg_hold=20,
        continuous_fluorescence=42,
        reported_design_only=18,
        material_cycle=3,
        two_stage_qualitative=2,
        process_only=24,
    )
    assert len({r["source_locator"] for r in STAGES if r["stage"] == "rate_only"}) == 11
    assert {r["source_locator"].split(";")[0] for r in STAGES if r["source_id"] == "HONG"} == {
        "Fig 1A",
        "Fig 5A",
    }
    for m, delays in [("PEM", {0, 6, 12}), ("DENO", {0, 24})]:
        group = [p for p in PAIRS if p["material"] == m]
        tids = {r["trajectory_id"] for r in group}
        assert len(tids) == 5 and all(
            {p["post_delay_h"] for p in group if p["trajectory_id"] == t} == delays for t in tids
        )
    for s in SOURCES:
        a = [r for r in STAGES if r["study"] == s["study"]]
        z = [p for p in PAIRS if p["study"] == s["study"]]
        s.update(
            stage_rows=len(a),
            numeric_rows=sum(r["value"] != "" for r in a),
            candidate_rows=len(z),
            candidate_track_ids=len({p["trajectory_id"] for p in z}),
            strict_triplets=sum(p["strict_eligible"] for p in z),
        )
    checks = dict(
        source_count=len(SOURCES),
        main_sources=6,
        rate_sources=3,
        named_parent_labels=sorted({r["parent_label"] for r in STAGES if r["parent_label"]}),
        verified_parents=0,
        stage_rows=len(STAGES),
        stage_kinds=Counter(r["kind"] for r in STAGES),
        candidate_rows=len(PAIRS),
        candidate_track_ids=len({p["trajectory_id"] for p in PAIRS}),
        candidates_by_status=hist,
        strict_triplets=sum(p["strict_eligible"] for p in PAIRS),
        fixed_ph_phenotype_triplets=sum(p["fixed_ph_numeric_triplet"] for p in PAIRS),
        dynamic_rg_endpoints=sum(not r["last_flag"] for r in arms),
        dynamic_rg_arms=len(arms),
        post_return_tracks=len(
            {p["trajectory_id"] for p in PAIRS if p["status"] == "post_return_series"}
        ),
        rate_coordinates=len(cells),
        ratios=sum(p["recovery_fraction"] != "" for p in PAIRS),
        ratio_boundary_tests=9,
        hong_table1_copied=0,
    )
    save("recovery_stages.csv", STAGES)
    save("recovery_pairs.csv", PAIRS)
    save("screening_log.csv", SOURCES)
    outputs = {
        f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(HOME.glob("*.csv"))
    }
    audit = dict(
        snapshot=DATE,
        generated_on=date.today().isoformat(),
        checks=checks,
        inputs_sha256=INPUTS,
        outputs_sha256=outputs,
    )
    (HOME / "audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(checks, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
