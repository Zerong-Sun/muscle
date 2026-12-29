"""Rebuild the C review. Inputs read-only. No sequences or article text exported."""

import csv
import hashlib
import json
import os
import shutil
import tempfile
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

C = Path(__file__).resolve().parent
D = C.parent.parent / "ph_window"
A = C.parent / "A"
S = Path("outputs/alkali-mac-training/optimization-v2/source-review")
P = Path("prd/alkali/ph_window_tasks")
root = Path.cwd()
hashes = {}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(p):
    raw = p.read_bytes()
    hashes[str(p.resolve().relative_to(root))] = sha(raw)
    if p.suffix in [".csv", ".tsv"]:
        return list(
            csv.DictReader(
                raw.decode("utf-8-sig").splitlines(keepends=True),
                delimiter="\t" if p.suffix == ".tsv" else ",",
            )
        )
    return raw.decode()


def key(r):
    return r["study"], r["material"]


def arm(r):
    return (*key(r), r["arm"], r["ph"], r["temperature_c"], r["hours"])


def group(rows, f):
    out = defaultdict(list)
    for r in rows:
        out[f(r)].append(r)
    return out


def nums(rows, field):
    return "|".join(
        f"{v:g}" for v in sorted({float(r[field]) for r in rows if r.get(field, "") != ""})
    )


def uniq(rows, k):
    return "|".join(sorted({str(r[k]) for r in rows if r.get(k)}))


def add_csv(dir, name, L):
    with (dir / name).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, list(dict.fromkeys(k for r in L for k in r)))
        w.writeheader()
        w.writerows(L)


def asjson(a):
    return json.dumps(a, ensure_ascii=False, indent=2) + "\n"


base = [r for r in read(D / "groups.csv") if r["partition"] == "base"]
assert {key(r) for r in base} <= {key(r) for r in read(D / "materials.csv")}
assert len(base) == json.loads(read(D / "groups.json"))["by_partition"]["base"]["groups"] == 105
assert len(group(base, key)) == 69
assert len([k for k, v in group(base, key).items() if "|" in nums(v, "ph")]) == 1
assert len([r for r in base if float(r["ph"]) >= 10 and int(r["chemical"]) == 0]) == 14
read(D / "audit_groups.py")
registry = read(A / "registry.csv")
support = read(A / "support.csv")
baseline = [r for r in registry if r["partition"] == "base"]
assert len(baseline) == 1432 and set(group(baseline, arm)) == set(group(base, arm))
assert Counter(r["family"] for r in baseline if float(r["ph"]) >= 10)["ovalbumin"] == 8
q = read(P / "inputs/C_sources.csv")
hist = [
    "ogasawara-hsa",
    "bovine-porcine-lactoglobulin",
    "taulier-chalikian-lactoglobulin",
    "ovalbumin-fold-and-chain",
    "decorin-s34a-sec-ph10",
    "vereman-hfbi",
]
inventory = read(D / "local_sources.csv")
for name in hist:
    assert any(name in str(i) for i in inventory)
    read(S / name / "README.md")
papers = {
    r["pool"]: r
    for r in read(D / "primary/papers.csv")
    if r["pool"] in ("in_situ", "ageing", "no_ph")
}
cells = [r for r in read(D / "primary/cells.csv") if r["pool"] in papers]
studies = (
    [r["doi"] or r["pmcid"] for r in q]
    + [
        "10.3390/antiox15111379",
        "10.1002/jms.1019",
        "10.1006/jmbi.2001.5188",
        "10.1074/jbc.M305926200",
        "10.1271/bbb.67.830",
        "10.3382/ps/pey024",
        "PMC13175769",
        "10.1016/j.procbio.2023.05.008",
    ]
    + [papers[p]["doi"] for p in ("in_situ", "ageing", "no_ph")]
)
# Manual evidence decisions. The three ovalbumin publications share one local dossier.
decisions = [
    (
        "摘要",
        "β-乳球蛋白",
        "热致聚集及寡聚体定性。盐和温度共同影响，摘要未逐点给出时间，需核原图。",
    ),
    ("索引", "烧伤大鼠血红蛋白", "无 DOI。仅有索引，未核到处理终浓度、时间和可归一化读数。"),
    (
        "原刊 2374 页图 3",
        "普通溶血液",
        "按可辨空心圆读图，缓冲比例随 pH 变化。不同配体与氧化状态的图线分开排除。",
    ),
    (
        "方法及摘要",
        "蛋白 A 亲和配体",
        "按碱浓度报告，缺最终 pH。SPR 是结合功能，纯度凝胶不能当暴露后的完整率。",
    ),
    ("索引", "胎儿血红蛋白估量", "未核到原表。混合血红蛋白的定量方法不能直接提供纯蛋白损伤量。"),
    ("摘要", "母血与脐血", "去污剂及样本组成有别，375 nm 信号不能拆成单一构型的保留率。"),
    (
        "原文及本地补表 3",
        "PT 和 Y59F",
        "两种构型各有两个 pH。pH 5.5 为对照，碱侧只有 12.5。过滤后可溶浓度不证明全链。",
    ),
    (
        "原文及 A 补表 S2 行号",
        "研究内 IgG 编号",
        "按材料和位点核查。另有上界删失 1 项，未重新下载全部补表。标题数量不计增量。",
    ),
    (
        "原刊图 5、8 和本地拓扑表",
        "人血清白蛋白 A3782",
        "图注明示 pH >13，保留为下界。条带和位点检出无比例，KOH 时间曲线与 NaOH 组分开。",
    ),
    (
        "原刊索引及本地转录图 1–3",
        "牛 B 型和猪混合来源",
        "加样前标称 pH。无平衡时长，离子强度有变。CD 温度单列，进样口温度不作暴露温度。",
    ),
    (
        "原刊索引及本地转录图 1–5",
        "牛乳球蛋白 A/B 混合",
        "缺停留时长。转变中点不作处理 pH，混合构型不拆。",
    ),
    (
        "原刊索引及本地转录图 1、表 II",
        "鸡 A1 卵清蛋白",
        "溶液 DSC 前后值对应 A 的同一差值。复溶晶体和解析残基属于选择性回收。",
    ),
    (
        "原刊摘要及本地转录图 1",
        "鸡 A1 卵清蛋白三种初态",
        "完整、预切口、预缺段各有独立对照。相同亲本，热转变不证明连续性。",
    ),
    (
        "原刊及本地转录图 1–3",
        "纯化鸡 OVAX",
        "凝胶与色谱分母不同，两个时长不配对。电位复测 pH 7，未注明唯一处理时长。",
    ),
    (
        "原刊索引及本地转录图 1H",
        "纯化 decorin S34A",
        "pH 10 实际 5 天，温度未定。SEC 是洗脱峰面积比例，0.0 保留报告精度。",
    ),
    (
        "论文索引及学位论文转录表 4.1–4.3",
        "纯化 HFBI",
        "峰质量无丰度，乳化功能另列。各 pH 配方不等，冷冻对照缺时长。",
    ),
    (
        "原文 XML 表 4",
        "牛血清白蛋白 A0281",
        "酸侧预透析、碱侧未透析，缓冲体系不同。室温缺具体值，保留各自相对时序。",
    ),
    (
        "原文 XML 表 3 与 CD 方法",
        "人及牛白蛋白",
        "储藏与 CD 复测分开。未处理组的溶剂不同，缺碱中直接读数。",
    ),
    (
        "原文 XML 表 3–5",
        "20% 人血清白蛋白",
        "只报酸碱试剂，最终 pH 未知。包括零时刻，三个条件不跨表合并。",
    ),
]
review = []
for i, (level, identity, reason) in enumerate(decisions):
    study = studies[i]
    name = hist[[0, 1, 2, 3, 3, 3, 4, 5][i - 8]] if 8 <= i < 16 else ""
    pmc = (
        q[i]["pmcid"]
        if i < 8
        else (
            "PMC" + ["3605742", "6155906", "6723850"][i - 16]
            if i >= 16
            else (study if study.startswith("PMC") else "")
        )
    )
    source = (
        "https://pmc.ncbi.nlm.nih.gov/articles/" + pmc + "/" if pmc else "https://doi.org/" + study
    )
    old = [r for r in registry if r["study"].lower() == study.lower()]
    review.append(
        dict(
            study=study,
            queue=q[i]["batch"] if i < 8 else ("history" if name else "primary"),
            dossier=name,
            pmcid=pmc,
            pmid=q[i]["pmid"] if i < 8 else "",
            source=source,
            extra_url=(
                "https://lirias.kuleuven.be/retrieve/12649c7f-63d6-40ff-9b02-9feb5fe2c785#page=110"
                if i == 15
                else ("https://pubmed.ncbi.nlm.nih.gov/" + q[i]["pmid"] + "/" if i < 8 else "")
            ),
            local=str(S / name / "README.md")
            if name
            else (
                str(P / "inputs/C_sources.csv")
                if i < 8
                else str((D / "primary/cells.csv").relative_to(root))
            ),
            identity_basis=identity,
            verification=level,
            existing_groups=len(group(old, arm)),
            existing_points=len(old),
            decision=reason,
        )
    )
assert [(r["existing_groups"], r["existing_points"]) for r in review if r["existing_groups"]] == [
    (12, 12),
    (48, 57),
    (1, 1),
]
R = []
fields = (
    "study material parent_id matrix arm ph temperature_c hours stage endpoint "
    "method denominator relation value unit source_locator match_status site "
    "material_label context_json stock_ph retest_ph ph_relation ph_basis "
    "temperature_assay_c time_original uncertainty a_record_id upper reason "
).split()


def append(**kwargs):
    r = dict.fromkeys(fields, "")
    r.update(kwargs)
    r["readout_id"] = f"C{len(R) + 1:04}"
    R.append(r)
    return r


for i, digest in enumerate(
    [
        "e0d94cfac92f5076772f23334f70689371a9770816b2c51d8ef221e7dce4f0df",
        "9b8bb7f09e618cc8ade9ac832d3f1d51b5be192e7b8685cd872d87abcae4068b",
    ],
    6,
):
    pmc = q[i]["pmcid"]
    path = Path(os.environ.get("C_ANCHOR_CACHE", "/tmp/muscle_ph_plan")) / (pmc + ".xml")
    url = f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}.1/{pmc}.1.xml"
    data = path.read_bytes() if path.is_file() else urllib.request.urlopen(url, timeout=40).read()
    assert sha(data) == digest
    assert q[i]["doi"] in {x.text for x in ET.fromstring(data).findall(".//article-id")}
    hashes[url] = digest
for r in baseline + [
    row for row in registry + support if row["study"] in studies[6:8] and row not in baseline
]:
    append(
        **{k: r[k] for k in fields if k in r},
        match_status="existing_A"
        if r["value"] and r["stage"] != "reference"
        else "existing_A_support",
        a_record_id=r["record_id"],
        retest_ph=r["return_ph"],
        ph_basis="A",
        ph_relation="=",
        time_original=r["hours_raw"] + " h",
        reason=r["gate_reason"] or r["exclusion_reason"] or "A 内部条件诊断",
    )
assert len(R) == 1443
assert len({r["a_record_id"] for r in R}) == len(R)
lu = [r for r in R if r["study"] == studies[7]]
assert len(lu) == 58 and len({(r["material"], r["site"], r["source_locator"]) for r in lu}) == 58
assert sum(r["upper"] == "2.0" and r["relation"] == "<" for r in lu) == 1
assert all(r["ph"] == "8.5" and r["hours"] == "168.0" and r["temperature_c"] == "40.0" for r in lu)

okuda = read(S / "okuda-fcgriia-p12/soluble_protein.tsv")
for t in okuda:
    matches = [
        r
        for r in R
        if r["study"] == studies[6]
        and r["material_label"] == t["construct"]
        and float(r["ph"]) == float(t["exposure_ph"])
        and float(r["hours"]) * 60 == float(t["exposure_duration_min"])
        and float(r["value"]) == float(t["measured_soluble_mg_ml"])
        and float(r["temperature_c"]) == float(t["exposure_temperature_c"])
        and r["source_locator"] == t["source_locator"]
    ]
    assert len(matches) == 1
    matches[0]["time_original"] = t["exposure_duration_min"] + " min"
assert len(okuda) == 16
yam = next(r for r in registry if r["study"] == studies[11])


def record(
    i,
    matrix,
    mat,
    condition,
    ph,
    temp,
    hours,
    stage,
    endpoint,
    method,
    denominator,
    value,
    unit,
    locator,
    kind="auxiliary",
    **kw,
):
    return append(
        study=studies[i],
        material=mat,
        matrix=matrix,
        arm=condition,
        ph=ph,
        temperature_c=temp,
        hours=hours,
        stage=stage,
        endpoint=endpoint,
        method=method,
        denominator=denominator,
        value=value,
        unit=unit,
        source_locator=locator,
        match_status=kind,
        reason=review[i]["decision"],
        relation=kw.pop("relation", "=" if value != "" else ""),
        ph_relation=kw.pop("ph_relation", "=" if ph != "" else ""),
        ph_basis=kw.pop("ph_basis", "reported" if ph != "" else "unknown"),
        time_original=kw.pop("time_original", str(hours) + " h" if hours != "" else ""),
        **kw,
    )


# Fig. 3: only distinguishable open-circle centres, page 7 rendered to 1040 x 1400.
# Log tick positions measured at 100%=109, 10%=401 and 1%=694.
for p, points in [
    (12.45, [(12, 127), (18, 138)]),
    (12.66, [(6, 153), (12, 198), (18, 237)]),
    (12.89, [(6, 390), (12, 531)]),
]:
    for minute, y in points:
        val = round(10 ** ((694 - y) / 292.5), 1)
        record(
            2,
            "hemolysate",
            "normal hemolysate",
            "control open circles",
            p,
            0,
            minute / 60,
            "neutralized_filtrate",
            "undenatured signal",
            "OD540",
            "zero-time comparator",
            val,
            "%",
            f"p2374 Fig.3 open circle {minute} min y={y}",
            "figure_estimate",
            stock_ph=7.4,
            relation="~",
            time_original=f"{minute} min",
            ph_basis="final mixture",
            context_json="varying phosphate/alkali ratio",
            lower_plot=round(10 ** ((694 - y - 3) / 292.5), 1),
            upper_plot=round(10 ** ((694 - y + 3) / 292.5), 1),
        )
for p in (6.7, 8.7):
    record(
        0,
        "protein",
        "β-lactoglobulin",
        "no salt",
        p,
        67.5,
        "",
        "heating",
        "oligomers",
        "light scattering + SEC",
        "qualitative",
        "",
        "",
        "Abstract",
        "qualitative",
        observation="detected",
    )
record(
    8,
    "protein",
    "A3782",
    "alkali + ascorbate",
    "",
    37,
    4,
    "post_exposure",
    "full-size band",
    "CBB gel",
    "relative to lane 5 and 6",
    "",
    "",
    "Fig.5 lane 10",
    "qualitative",
    ph_relation=">",
    ph_lower=13,
    observation="diminished",
    ph_basis="caption lower bound",
)
bridge = read(S / hist[0] / "native_bridge_mapping.tsv")
assert (
    sum(
        r["reported_dha_left"] == "reported" and r["reported_dha_right"] == "reported"
        for r in bridge
    )
    == 5
)
for t in bridge:
    for side in ("left", "right"):
        if t["reported_dha_" + side] == "reported":
            record(
                8,
                "protein",
                "A3782",
                "alkali + ascorbate",
                "",
                37,
                4,
                "post_exposure",
                "Dha detection",
                "MS",
                "site detected, no abundance",
                "",
                "",
                "Fig.8 mature Cys " + t["mature_cysteine_" + side],
                "qualitative",
                site=t["mature_cysteine_" + side],
                observation="reported",
            )
for t in read(S / hist[1] / "alkaline_conformation_readouts.tsv"):
    record(
        9,
        "purified_pool" if "pool" in t["material_id"] else "protein",
        t["material_id"],
        t["buffer"],
        t["nominal_ph"],
        "",
        "",
        "in_situ",
        t["readout"],
        t["assay"],
        t["denominator_scope"],
        t["approx_value_percent"],
        "%",
        t["source_locator"],
        relation="~",
        stock_ph=t["nominal_ph"],
        ph_basis="nominal before protein",
        temperature_assay_c=t["measurement_temperature_c"],
        observation=t["source_limit"],
    )
for t in read(S / hist[2] / "observations.tsv"):
    p = t["ph_or_scope"]
    record(
        10,
        "variant_mix",
        t["material"],
        p,
        "6" if p == "approximately 6" else ("12.35" if p == "12.35" else ""),
        "",
        "",
        "in_situ" if "transition" not in p else "fit",
        t["readout"],
        t["assay"],
        p,
        t["value"],
        t["unit"],
        t["source_locator"],
        uncertainty=t["published_plus_minus"],
        temperature_assay_c=t["temperature_c"],
        relation="~" if "approximate" in t["unit"] else "=",
        ph_relation="~" if "approximately" in p else ("=" if p == "12.35" else ""),
    )
for t in read(S / hist[3] / "readouts.tsv"):
    i = ["Yamasaki_2003", "Yamamoto_2003", "Akazawa_2018"].index(t["source"]) + 11
    st = t["state"]
    m = [yam["material"], st.removesuffix(" exposed"), t["material"]][i - 11]
    ep = t["assay_endpoint"]
    h = t["exposure_h"]
    duplicate = i == 11 and st in ("untreated", "alkaline-treated desalted liquid")
    if duplicate:
        assert t["value"] == yam["pre" if h == "0" else "post"]
    kind = (
        "existing_component"
        if duplicate
        else (
            "control"
            if h == "0"
            else (
                "new_condition_candidate"
                if i == 12
                else ("new_readout" if i == 11 else "auxiliary")
            )
        )
    )
    method = (
        "DSC"
        if "DSC" in ep
        else (
            "crystallography"
            if "residues" in ep
            else (
                "SDS-PAGE"
                if "SDS" in ep
                else ("cation exchange" if "proportion" in ep else "zeta potential")
            )
        )
    )
    record(
        i,
        "protein",
        m,
        st,
        t["alkaline_ph"],
        t["alkaline_temp_c"],
        h,
        "reference" if h == "0" else ("recovered_crystal" if "crystal" in st else "post_treatment"),
        ep,
        method,
        t["denominator_or_scope"],
        t["value"],
        t["unit"],
        t["source_locator"],
        kind,
        parent_id="P01012" if i in (11, 12) else "",
        a_record_id=yam["record_id"] if duplicate else "",
        retest_ph="7" if "zeta" in ep else "",
        relation="~" if "approximate" in ep else "=",
        material_label=t["material"],
        context_json="glycine-NaOH + heat" if i < 13 else "purified fractions",
    )
for t in read(S / hist[4] / "sec_peak_fractions.tsv"):
    for part in ("main", "HMW", "LMW"):
        record(
            14,
            "protein",
            "decorin S34A",
            t["source_condition"],
            t["exposure_pH"],
            "",
            120 if t["actual_length"] == "5 days" else "",
            "post_exposure",
            part + " peak area",
            "SEC",
            "total eluted area",
            t["sec_" + part + "_area_pct"],
            "%",
            t["source"],
            time_original=t["actual_length"],
        )
g = {r["group_id"]: r for r in read(S / hist[5] / "storage_groups.tsv")}
for fn in ("esi_mass_signals", "emulsion_activity"):
    for t in read(S / hist[5] / (fn + ".tsv")):
        v = g[t["group_id"]]
        ms = fn.startswith("esi")
        record(
            15,
            "protein",
            "HFBI",
            v["group_id"],
            v["storage_ph"] if v["status"] != "unstored" else "",
            v["storage_temperature_c"],
            v["storage_duration_h"],
            "post_storage" if v["status"] == "stored" else v["status"],
            "mass" if ms else "emulsion activity",
            "ESI-MS" if ms else "EAI",
            "mass of detected species" if ms else "per gram",
            t["mass_da" if ms else "eai_mean_m2_g"],
            "Da" if ms else "m²/g",
            t["source_locator"],
            "auxiliary" if ms else "functional",
            uncertainty=t["reported_plus_minus_da" if ms else "eai_sd_m2_g"],
            retest_ph=t.get("eai_test_solution_ph", ""),
            context_json=v["storage_matrix"],
        )
xml = {}
for pool, meta in papers.items():
    p = Path(os.environ.get("C_XML_CACHE", "/tmp/muscle_ph_recovery")) / (
        "PMC" + meta["pmcid"] + ".xml"
    )
    data = p.read_bytes() if p.exists() else urllib.request.urlopen(meta["xml"], timeout=40).read()
    assert sha(data) == meta["sha256"]
    hashes[meta["xml"]] = sha(data)
    xml[pool] = ET.fromstring(data)
for row in cells:
    pool = row["pool"]
    t, j, k = [int(row[f]) for f in ("table", "tr_1based", "cell_1based")]
    tr = xml[pool].findall(".//table-wrap")[t - 1].findall(".//tr")[j - 1]
    v = ["".join(x.itertext()).strip() for x in tr]
    raw = v[k - 1]
    loc = f"PMC{row['pmcid']} T{t} tr{j} cell{k}"
    if pool == "in_situ":
        tm = v[k - 2]
        h = 0 if tm == "Initial reading" else int(tm.split()[-1]) * (24 if k == 2 else 168)
        assert not h or tm.startswith("Day" if k == 2 else "Week")
        record(
            16,
            "protein",
            "BSA A0281",
            "phosphate, dialyzed" if k == 2 else "borate, no dialysis",
            2 if k == 2 else 9,
            "",
            h,
            "in_situ",
            "α-helix",
            "far UV CD Eq.9A",
            "secondary structure estimate",
            raw.rstrip("%"),
            "%",
            loc,
            "context_time" if h else "control",
            time_original=tm,
            context_json="room temperature",
        )
    elif pool == "ageing":
        aged = v[0].startswith("A")
        record(
            17,
            "protein",
            v[0][-3:],
            v[0],
            9.2 if aged else "",
            3 if aged else "",
            96 if aged else "",
            "after_storage" if aged else "reference",
            "α-helix",
            "CD",
            "secondary structure estimate",
            raw,
            "%",
            loc,
            "new_condition_candidate" if aged else "control",
            retest_ph=7.4,
            temperature_assay_c=25,
            time_original="4 days" if aged else "",
            context_json="Gly/NaOH" if aged else "Tris-HCl",
        )
    else:
        val, err = raw.split(" ± ")
        record(
            18,
            "protein",
            "HSA 20%",
            {3: "0.63 M HNO3", 4: "1.2 mM HNO3", 5: "1.2 mM KOH"}[t],
            "",
            "",
            float(v[0]) / 3600,
            "in_situ",
            "α-helix",
            "FTIR",
            "amide I deconvolution",
            val,
            "%",
            loc,
            "missing_final_pH",
            uncertainty=err,
            time_original=v[0] + " s",
        )
assert len(cells) == 65
assert sum(r["match_status"] == "new_condition_candidate" for r in R) == 5
assert len([r for r in R if r["study"] == studies[8] and r["site"]]) == 13
assert max(r["hours"] for r in R if r["study"] == studies[16] and r["ph"] == 9) == 8 * 168
assert max(r["hours"] for r in R if r["study"] == studies[16] and r["ph"] == 2) == 6 * 24
assert sum(r["study"] == studies[18] and r["ph"] == "" for r in R) == 45
assert all(r["source_locator"] and r["reason"] for r in R)
assert sum(r["match_status"] == "existing_A" for r in R) == 1438
assert sum(r["match_status"] == "existing_A_support" for r in R) == 5
for r in review:
    pts = [row for row in R if row["study"] == r["study"]]
    r["review_rows"] = len(pts)
    r["match_status"] = uniq(pts, "match_status") or "pending_source"
    r["new_condition_candidates"] = sum(x["match_status"] == "new_condition_candidate" for x in pts)
    r["confirmed_new_parents"] = 0
# Include the seven background A sources not on the review list.
for study, rows in group(
    [r for r in baseline if r["study"] not in studies], lambda x: x["study"]
).items():
    review.append(
        dict(
            study=study,
            queue="baseline",
            source=rows[0]["source_url"],
            local="evaluations/2026-12-29/ph_window_runs/A/registry.csv",
            identity_basis=uniq(rows, "identity"),
            verification="A signed registry",
            existing_groups=len(group(rows, arm)),
            existing_points=len(rows),
            review_rows=len(rows),
            decision="沿用 A 的碱侧观测与身份限制，仅作比较基线。",
            match_status="existing_A",
            new_condition_candidates=0,
            confirmed_new_parents=0,
        )
    )
gap = []


def alkaline(r):
    return r["ph"] != "" and float(r["ph"]) >= 8 and r["ph_relation"] == "="


def pos(r):
    return r["hours"] != "" and float(r["hours"]) > 0


for (study, m, e, site), rows in group(R, lambda r: (*key(r), r["endpoint"], r["site"])).items():
    existing = [r for r in rows if r["match_status"] == "existing_A" and alkaline(r)]
    new = [r for r in rows if not r["match_status"].startswith("existing") and alkaline(r)]
    candidate = [
        r
        for r in existing + new
        if pos(r)
        and r["temperature_c"] != ""
        and r["value"] != ""
        and r["match_status"] in ("existing_A", "new_condition_candidate")
        and r["stage"] not in ("unknown", "post_exposure_unspecified")
    ]
    grad = []
    times = []
    for axis, other, out in [("ph", "hours", grad), ("hours", "ph", times)]:
        for subset in group(
            candidate,
            lambda x, other=other: tuple(
                x[k]
                for k in [
                    "matrix",
                    "method",
                    "denominator",
                    "unit",
                    "stage",
                    "context_json",
                    "temperature_c",
                    "retest_ph",
                    other,
                ]
            ),
        ).values():
            if "|" in nums(subset, axis):
                out.append(uniq(subset, "readout_id"))
    miss = [
        label
        for col, label in [
            ("ph", "暴露 pH"),
            ("hours", "时长"),
            ("temperature_c", "温度"),
            ("parent_id", "亲本"),
            ("value", "定量值"),
        ]
        if any(
            r[col] == ""
            for r in rows
            if r["match_status"] not in ("control", "existing_component", "existing_A_support")
        )
    ]
    if not grad:
        miss.append("同背景多点 pH")
    if not times:
        miss.append("同背景多正时长")
    flags = []
    if len(nums(existing + new, "ph").split("|")) > 1 and not grad:
        flags.append("nominal_only")
    if study == studies[16]:
        flags.append("ambient_series")
    if study == studies[2]:
        flags.append("figure_only_mixed")
    if study == studies[18]:
        flags.append("reagent_only")
    if times:
        flags.append("time_candidate")
    gap.append(
        dict(
            study=study,
            material=m,
            parent_id=uniq(rows, "parent_id"),
            endpoint=e,
            site=site,
            old_ph=nums(existing, "ph"),
            old_hours=nums(existing, "hours"),
            additional_ph=nums(new, "ph"),
            additional_hours=nums(new, "hours"),
            method=uniq(rows, "method"),
            same_method=len({r["method"] for r in rows}) == 1,
            stage=uniq(rows, "stage"),
            co_stress=uniq(rows, "context_json") or uniq(rows, "arm"),
            temperature_c=nums(rows, "temperature_c"),
            missing="|".join(miss),
            scope="|".join(flags) or "descriptive",
            limits=uniq(rows, "reason"),
            gradient_ids=";".join(grad),
            time_ids=";".join(times),
            all_ids=uniq(rows, "readout_id"),
        )
    )
assert not any(r["gradient_ids"] for r in gap)
stats = {
    "readouts": len(R),
    "sources": len(review),
    "gaps": len(gap),
    "time_materials": len({key(r) for r in gap if r["time_ids"]}),
    "time_endpoint_site_sets": sum(bool(r["time_ids"]) for r in gap),
    "nominal_materials_with_auxiliary": len({key(r) for r in gap if "nominal_only" in r["scope"]}),
    "counts": dict(Counter(r["match_status"] for r in R)),
}
print(asjson(stats))


def save(out):
    for fn, data in [
        ("alkaline_gaps.csv", gap),
        ("alkaline_readouts.csv", R),
        ("source_review.csv", review),
    ]:
        add_csv(out, fn, data)
    (out / "audit.json").write_text(asjson({"inputs": hashes, "stats": stats}))


names = ["alkaline_gaps.csv", "alkaline_readouts.csv", "source_review.csv", "audit.json"]
with tempfile.TemporaryDirectory(dir=C) as a, tempfile.TemporaryDirectory(dir=C) as b:
    save(Path(a))
    save(Path(b))
    assert all((Path(a) / n).read_bytes() == (Path(b) / n).read_bytes() for n in names)
    # Archive files only when results have changed.
    if any((C / n).is_file() and (C / n).read_bytes() != (Path(a) / n).read_bytes() for n in names):
        archive = (
            C
            / "history"
            / sha(b"".join((C / n).read_bytes() for n in names if (C / n).exists()))[:16]
        )
        archive.mkdir(parents=True, exist_ok=True)
        for n in names + ["handoff.json"]:
            if (C / n).exists() and not (archive / n).exists():
                shutil.copyfile(C / n, archive / n)
    for n in names:
        os.replace(Path(a) / n, C / n)
if (C / "README.md").is_file():
    names += ["README.md", "review.py"]
    handoff = dict(
        task="C",
        status="ready",
        as_of=str(date.today()),
        files=names,
        local_only=["alkaline_readouts.csv"],
        checks=[
            "105 base groups, 69 study materials, 14 extreme, 8 OVA and 6 Okuda",
            "1 original nominal multi-pH material, 0 matched base gradients",
            "16/16 Okuda rows, Lu 48 groups and 57 points + 1 limit",
            "6+2 queue, 6 dossiers and 65 primary cells",
            "5 candidate conditions, no admitted new parents",
            "repeat serialization and source hashes",
        ],
        open_items=[
            "PMC2094677/PMC477492 index only. PMC1300999/PMC498420 abstract only.",
            "Confirm identity before merge. Recheck figure points independently.",
            "Article figures from historical transcription are provisional. C does not modify A.",
        ],
        consumers=["G", "H"],
        sha256={n: sha((C / n).read_bytes()) for n in names},
    )
    (C / "handoff.json").write_text(asjson(handoff))
