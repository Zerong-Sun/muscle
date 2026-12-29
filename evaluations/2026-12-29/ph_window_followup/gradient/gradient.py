"""Rebuild an audit of published data. No source database writes or sequence fields."""

import concurrent.futures
import csv
import hashlib
import json
import os
import re
import sqlite3
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path

OUT = Path(__file__).resolve().parent
ROOT = Path.cwd()
RUN = OUT.parent.parent / "ph_window_runs"
CACHE = Path(os.environ.get("PH_GRADIENT_CACHE", "/tmp/muscle_ph_followup/gradient"))
CACHE.mkdir(parents=True, exist_ok=True)
SRC = Path("outputs/alkali-mac-training")
DB = SRC / "ephod-training/data/training.sqlite"
OLD = SRC / "optimization-v2/source-review"


def dig(data):
    return hashlib.sha256(data).hexdigest()


def read(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t" if p.suffix == ".tsv" else ","))


def write(name, rows):
    with (OUT / name).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def text(x):
    return " ".join("".join(x.itertext()).split())


def obtain(path, url, digest):
    if not path.is_file():
        for i in range(3):
            try:
                data = urllib.request.urlopen(url, timeout=120).read()
                assert dig(data) == digest
                path.write_bytes(data)
                break
            except (TimeoutError, OSError):
                if i == 2:
                    raise
                time.sleep(2 + i)
    data = path.read_bytes()
    assert dig(data) == digest, path
    return data


def xmlfile(r):
    data = obtain(CACHE / r["url"].split("/")[-1], r["url"], r["sha256"])
    doc = ET.fromstring(data)
    assert (doc.findtext('.//article-id[@pub-id-type="doi"]') or "").lower() == r["doi"]
    return r["pmcid"], doc


queries = read(OUT / "queries.csv")
hits = read(OUT / "query_ids.csv")
ids = {r["pmcid"] for r in hits if r["pmcid"]}
qcounts = Counter(r["query_id"] for r in hits)
assert len(ids) == 623 and len(hits) == 760 and len(qcounts) == 21
for q in queries:
    if q["engine"] == "web":
        continue
    assert int(q["hits"]) == qcounts[q["id"]]
    f = CACHE / ("q" + str(int(q["id"][2:])) + ".json")
    if f.exists():
        assert dig(f.read_bytes()) == q["snapshot_sha256"]
        data = json.loads(f.read_bytes())
        assert data["request"]["queryString"] == q["query"]
        assert [x.get("pmcid", "") for x in data["resultList"]["result"]] == [
            r["pmcid"] for r in hits if r["query_id"] == q["id"]
        ]
    # Optional fresh lookup is for checking index drift, never for replacing the snapshot.
    if os.environ.get("REFRESH_GRADIENT") == "1":
        url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
            {"query": q["query"], "format": "json", "pageSize": 250}
        )
        result = json.load(urllib.request.urlopen(url, timeout=65))
        print(q["id"], "then", q["hits"], "now", result["hitCount"])
sources = {r["pmcid"]: r for r in read(OUT / "xml_manifest.csv")}
assert len(sources) == 62 and set(sources) - ids == {"PMC6905150", "PMC2192414"}
with concurrent.futures.ThreadPoolExecutor(3) as pool:
    docs = dict(pool.map(xmlfile, sources.values()))

# Source review separates strict, estimated, single-pH and process-only evidence.
notes = {
    "PMC2192414": (
        "acid_only",
        "PDF pp.120–123, SDS-PAGE, ANS, CD。原文研究中性转弱酸，XML 无正文，另核 PDF，无双碱侧。",
    ),
    "PMC6905150": (
        "acid_only",
        "图 4 的 CD 从 pH 8 到 3，只有一个碱侧端点。抑制活性与结合信号未当作结构量。",
    ),
    "PMC9967780": (
        "figure_only",
        "图 1b，I 型胶原，混合后仪表定 pH，时温可对齐。图读浊度表征组装，不能换算整链存留。",
    ),
    "PMC10855866": (
        "no_hold",
        "图 7E 结果段。αS1 酪蛋白 CD 谷位及对应椭圆率，缺停留时间、配方与温度，7F 另测。",
    ),
    "PMC11617681": (
        "no_hold",
        "表 1，5% 水相卵清蛋白。预试时温组合未逐行关联，沉降分母定义不足。不借用巴氏条件。",
    ),
    "PMC11241723": (
        "mixture",
        "表 1，无磁场，猪肉先处理后分离肌原纤维组分，热转变有选择性。另臂磁场和温度未匹配，排除。",
    ),
    "PMC9364021": (
        "mixture",
        "表 1，仅取无超声紫苏分离蛋白的回调粒径与电位。配对时间明确，复测延迟未知，使用范围受限。",
    ),
    "PMC11203782": (
        "stock",
        "表 3 为不同提取溶剂标称 pH、不同回收组成的酒糟混合蛋白。原料加入后实测 pH 未核到。",
    ),
    "PMC10340486": (
        "temperature_missing",
        "表 1 只报室温。藜麦提取与等电沉淀选择不同组分，不视作相同受测实体。",
    ),
    "PMC10817565": (
        "no_hold",
        "图 3–5，鱼皮胶原不同 pH 的红外信号缺明确暴露时长及温度。微观结构和电位另测。",
    ),
    "PMC11933183": (
        "estimate_or_buffer",
        "图 3、4，纯化色素蛋白只核到约数或曲线，缓冲液 pH 与样品终值须核，脱色不代表主链断裂。",
    ),
    "PMC9958788": (
        "temperature_missing",
        "图 7，梭鱼胶原有多点溶解曲线。萃取温度与独立溶解试验温度未明确绑定，图值不作原表。",
    ),
    "PMC11336609": (
        "changing_formula",
        "表 1 与表 3，卵清蛋白溶剂配比随 pH 变化。黏度、扩散及热力学估计不转损伤率。",
    ),
    "PMC13341045": (
        "changing_formula",
        "表 1、3、5，榛子分离蛋白的压力随 pH 变化，需匹配同压力再核时长。",
    ),
    "PMC12489620": ("single_base", "表 1，实际乳球蛋白对比为 7.4 与 11，其他处理含纳米颗粒。"),
    "PMC9180759": (
        "single_base",
        "鸡血清白蛋白主要对比酸、中性、一个碱侧。检测缓冲液不是额外暴露。",
    ),
    "PMC12428537": ("acid_only", "表 1 稻米白蛋白是 pH 2 和 7，表首数字为加热时长。"),
    "PMC8840737": ("single_base", "表中 2S/7S/11S 是组分，CD 只有单个碱侧 pH。"),
    "PMC8471907": ("single_base", "不同分离法不能补成同一组分的两级碱侧，二级结构表仅见 pH 9。"),
    "PMC8387769": ("single_base", "二级结构热处理表中只有单一 pH 9，其他数字为温度。"),
    "PMC11157214": ("single_base", "表 2 实验背景下碱侧仅 9.5，添加不同成分不能增补 pH。"),
}
overview = []
for pmc, r in sources.items():
    doc = docs[pmc]
    # Literal pH mentions can also be analytical buffers. A hit is never an exposure by itself.
    nums = sorted(
        set(
            re.findall(
                r"(?i)\bpH\s*(?:=|:)?\s*((?:[89]|1[0123])(?:\.\d+)?)(?!\d)",
                " ".join(text(x) for x in doc.findall(".//body//p")),
            )
        )
    )
    code, note = notes.get(
        pmc, ("screen_only", "仅初筛原文表头及碱性关键词，未进入数值复核，不推断无梯度。")
    )
    overview.append(
        dict(
            pmcid=pmc,
            study=r["doi"],
            source="https://pmc.ncbi.nlm.nih.gov/articles/" + pmc + "/",
            batch="F_transfer" if pmc not in ids else "EuropePMC",
            n_tables=len(doc.findall(".//table-wrap")),
            literal_ph_mentions="|".join(nums),
            decision=code,
            reason=note,
        )
    )
assert "pH 8.0 to pH 3.0" in text(docs["PMC6905150"])
assert not docs["PMC2192414"].findall(".//body//p")
assert len([r for r in overview if r["batch"] == "F_transfer"]) == 2
data = []
details = []
exchange = (OUT.parent / "exchange.csv").read_text(encoding="utf-8-sig").strip().split(",")


def add(
    *,
    pmc,
    locator,
    material,
    parent,
    identity,
    arm,
    stage,
    method,
    ep,
    den,
    unit,
    val,
    reason,
    context="",
    old="",
    study="",
    rights="",
    ph="",
    h="",
    temp="",
    rph="",
    qual="exact",
    ref="",
    matrix="protein",
    stock="",
    err="",
    etype="",
    plot="",
    raw="",
    assay_temp="",
):
    rid = f"GR{len(data) + 1:04}"
    src = sources.get(pmc, {})
    if not rights:
        license = src["license"]
        rights = "open" if "/licenses/by/" in license else ("restricted" if license else "unknown")
    row = [
        rid,
        study or src["doi"],
        pmc,
        locator,
        material,
        parent,
        identity,
        arm,
        stage,
        ph,
        h,
        temp,
        rph,
        "",
        method,
        ep,
        den,
        unit,
        val,
        qual,
        ref,
        context or "isolated_" + rid,
        old,
        rights,
        reason,
    ]
    data.append(dict(zip(exchange, row, strict=True)))
    details.append(
        dict(
            record_id=rid,
            old_id=old,
            matrix=matrix,
            stock_ph=stock,
            temperature_assay_c=assay_temp,
            raw_cell=raw,
            uncertainty=err,
            uncertainty_type=etype,
            plot_range=plot,
            limit=reason,
        )
    )
    return rid


prior = read(RUN / "C/alkaline_readouts.csv")
local = read(OLD / "bovine-porcine-lactoglobulin/alkaline_conformation_readouts.tsv")
ova = read(OLD / "ovalbumin-fold-and-chain/readouts.tsv")
agedmeta = next(
    r for r in read(OUT.parent.parent / "ph_window/primary/papers.csv") if r["pool"] == "ageing"
)
aged = ET.fromstring(obtain(CACHE / "PMC6155906.1.xml", agedmeta["xml"], agedmeta["sha256"]))


def rows(t):
    return [[text(cell) for cell in tr] for tr in t.findall(".//tr")]


albumin = rows(aged.findall(".//table-wrap")[2])
refs = {}
for r in prior:
    blg = r["material"] == "BLG-B" and float(r["ph"]) >= 8
    yy = r["study"] == "10.1271/bbb.67.830"
    aa = r["study"] == agedmeta["doi"]
    if not any([blg, yy, aa]):
        continue
    baseline = r["stage"] == "reference"
    if blg:
        matches = [
            t
            for t in local
            if t["material_id"] == r["material"]
            and t["readout"] == r["endpoint"]
            and t["nominal_ph"] == r["ph"]
            and t["approx_value_percent"] == r["value"]
            and not t["conditioning_duration_h"]
        ]
        assert len(matches) == 1
        reason = "加样前 pH，离子强度可变，缺停留时间。CD 测温不填处理温度。"
    elif yy:
        matches = [
            t
            for t in ova
            if t["source"] == "Yamamoto_2003"
            and t["state"] == r["arm"]
            and t["value"] == r["value"]
            and t["alkaline_ph"] == r["ph"]
            and t["exposure_h"] == r["hours"]
        ]
        assert len(matches) == 1
        reason = "三个前处理初态共享参考亲本，每一初态仅有单个碱侧点。"
    else:
        assert len([x for x in albumin if x[0] == r["arm"] and x[2] == r["value"]]) == 1
        reason = "各物种只有一次碱侧储藏。圆二色谱在另一 pH 下复测，延迟未核。"
    rid = add(
        pmc="PMC6155906" if aa else "",
        study=r["study"],
        locator=r["source_locator"],
        material=r["material"],
        parent="P01012" if yy else ("bovine-beta-lactoglobulin" if blg else r["material"]),
        identity="entity",
        arm=r["arm"] + ("_stock_" + r["ph"] if blg else ""),
        stage="baseline" if baseline else ("during" if blg else ("returned" if aa else "other")),
        ph="" if blg else r["ph"],
        stock=r["ph"] if blg else "",
        temp=r["temperature_c"],
        h=r["hours"],
        method=r["method"],
        ep=r["endpoint"],
        den=r["denominator"],
        unit=r["unit"],
        val=r["value"],
        reason=reason,
        old=r["readout_id"],
        rights="open" if aa else "unknown",
        rph=r["retest_ph"] if not baseline else "",
        qual="estimate" if blg else "exact",
        assay_temp=r["temperature_assay_c"],
        ref=refs.get(r["material"], ""),
    )
    if baseline:
        refs[r["material"]] = rid
for doi, note in [
    ("10.1002/jms.1019", "牛乳球蛋白 B 六条，原液 pH 与实测暴露 pH 分开。"),
    ("10.1271/bbb.67.830", "三初态和各自参照，按本地原图转录复核。"),
    (agedmeta["doi"], "表 3 原文 XML，牛与人各一个处理和一个参照。"),
]:
    overview.append(
        dict(
            pmcid="PMC6155906" if doi == agedmeta["doi"] else "",
            study=doi,
            source="https://doi.org/" + doi,
            batch="C_recheck",
            n_tables="",
            literal_ph_mentions="",
            decision="existing",
            reason=note,
        )
    )
assert len(data) == 16
assert sum(r["old_id"] and r["stage"] != "baseline" and r["ph"] != "" for r in data) == 5


def cell(s):
    val, err = s.replace("−", "-").replace("–", "-").split("±")
    return val.strip(), err.strip().split()[0]


def tab(pmc):
    t = docs[pmc].find(".//table-wrap")
    assert text(t.find("label")) == "Table 1"
    return rows(t), t.attrib["id"]


def location(tid, j, k):
    return f"T1 #{tid} tr{j} cell{k}"


p = "PMC11617681"
T, t = tab(p)
for j, row in enumerate(T[1:], 2):
    ph, s = row
    if float(ph) < 8:
        continue
    v, e = cell(s)
    add(
        pmc=p,
        locator=location(t, j, 2),
        material="ovalbumin 5% in water",
        parent="P01012",
        identity="entity",
        arm="aqueous_" + ph,
        stage="other",
        ph=ph,
        method="sedimentation",
        ep="sedimentation",
        den="",
        unit="%",
        val=v,
        err=e,
        raw=s,
        etype="SE",
        reason=notes[p][1],
    )
p = "PMC10855866"
casein = text(docs[p].find(".//body"))
strip = casein.split("At alkaline pH values, the minimum was shifted to ")[1].split("Therefore")[0]
peaks = re.findall(r"(\d+) nm \((−[0-9,]+) Grad·cm2·dmol−1\) at pH (\d+)", strip)
assert len(peaks) == 2
for wave, ellipt, ph in peaks:
    for ep, val, unit in [
        ("CD_minimum_wavelength", wave, "nm"),
        (
            "molar_ellipticity_at_minimum",
            ellipt.replace(",", "").replace("−", "-"),
            "deg cm² dmol⁻¹",
        ),
    ]:
        add(
            pmc=p,
            locator="Results Fig 7E, pH " + ph + " " + ep,
            material="human αS1-casein",
            parent="human-αS1-casein",
            identity="entity",
            arm="CD_" + ph,
            stage="during",
            ph=ph,
            method="CD",
            ep=ep,
            den="spectral minimum" if unit == "nm" else "molar ellipticity",
            unit=unit,
            val=val,
            reason=notes[p][1],
        )
p = "PMC11241723"
T, t = tab(p)
assert [row[0] for row in T[1:5]] == ["MP", "MP-9", "MP-10", "MP-11"]
assert "4 °C for 20 min thereafter" in text(docs[p].find(".//body"))
for j, row in enumerate(T[1:5], 2):
    ref = j == 2
    for k, ep in enumerate(["T1", "T2", "dH1", "dH2"], 2):
        unit = "°C" if k < 4 else "mJ/g"
        assert unit in T[0][k - 1]
        s = row[k - 1]
        v, e = cell(s)
        r = add(
            pmc=p,
            locator=location(t, j, k),
            material="pork myofibrillar fraction",
            parent="pork-MP",
            identity="unknown",
            arm=row[0],
            stage="baseline" if ref else "other",
            ph="" if ref else row[0].split("-")[1],
            temp="" if ref else 4,
            h="" if ref else 20 / 60,
            rph="" if ref else 6.5,
            method="DSC",
            ep=ep,
            den="transition peak" if k < 4 else "g of sample",
            unit=unit,
            val=v,
            err=e,
            etype="SD; n=3",
            raw=s,
            reason=notes[p][1],
            context="" if ref else "GR-MP-no-field",
            matrix="mixed_extract",
            ref=refs.get("MP" + ep, ""),
        )
        if ref:
            refs["MP" + ep] = r
p = "PMC9364021"
T, t = tab(p)
assert "25 °C for 2 h" in text(docs[p].find(".//body"))
for k, arm in enumerate(T[0], 1):
    if arm not in ("PPI", "PPI-10", "PPI-12"):
        continue
    ref = arm == "PPI"
    for j, ep in enumerate(["particle_size", "zeta_potential"], 2):
        s = T[j - 1][k - 1]
        v, e = cell(s)
        unit = "nm" if j == 2 else "mV"
        assert unit in T[j - 1][0]
        r = add(
            pmc=p,
            locator=location(t, j, k),
            material="perilla protein isolate",
            parent="perilla-PPI",
            identity="unknown",
            arm=arm,
            stage="baseline" if ref else "returned",
            ph="" if ref else arm.split("-")[1],
            temp="" if ref else 25,
            h="" if ref else 2,
            rph="" if ref else 7,
            method="ZetaSizer",
            ep=ep,
            den="isolated dispersion",
            unit=unit,
            val=v,
            err=e,
            etype="reported ±",
            raw=s,
            reason=notes[p][1],
            context="" if ref else "GR-PPI-no-US",
            matrix="mixed_isolate",
            ref=refs.get("PPI" + ep, ""),
        )
        if ref:
            refs["PPI" + ep] = r
p = "PMC9967780"
fig_url = "https://mdpi-res.com/d_attachment/ijms/ijms-24-03889/article_deploy/html/images/ijms-24-03889-g001.png"
fig_hash = "227721c756d7b7adffc353140d2f7ed0545b16b56e7de0245250ae5920a67a0a"
fig = obtain(CACHE / "collagen.png", fig_url, fig_hash)
assert int.from_bytes(fig[16:20], "big") == 3986 and int.from_bytes(fig[20:24], "big") == 2037
assert "every 2 min at 37 °C" in text(docs[p].find(".//body"))


# Tick coordinates are specific to the publisher image at its native size.
def ntu(y):
    return round((1830 - y) * 1200 / (1830 - 1001))


for v in read(OUT / "figure_centres.csv"):
    sec, x, y = map(int, (v["seconds"], v["x"], v["y"]))
    assert abs(x - (226 + sec * 0.576)) < 4 and sec % 120 == 0
    add(
        pmc=p,
        locator=f"Fig.1b {v['color']}, {sec} s",
        material="rat tail type-I collagen",
        parent="rat_type_I_collagen",
        identity="entity",
        arm="collagen_" + v["ph"],
        stage="during",
        ph=v["ph"],
        h=sec / 3600,
        temp=37,
        method="TB300 IR turbidimetry",
        ep="turbidity",
        den="collagen dispersion",
        unit="NTU",
        val=ntu(y),
        qual="estimate",
        reason=notes[p][1],
        context="GR-collagen-MEM",
        plot=f"{ntu(y + 12)}..{ntu(y - 12)}",
        etype="±12 px sensitivity",
    )
assert len(data) == 53 and len(details) == len(data)
assert len({r["record_id"] for r in data}) == len(data)
assert len(
    {(r["study"], r["locator"], r["material"], r["arm"], r["endpoint"]) for r in data}
) == len(data)
assert all(
    not r["reference_id"]
    or any(
        c["record_id"] == r["reference_id"]
        and c["stage"] == "baseline"
        and c["material"] == r["material"]
        and c["endpoint"] == r["endpoint"]
        for c in data
    )
    for r in data
)
assert len({r["old_id"] for r in data if r["old_id"]}) == 16
assert len({r["study"] for r in data}) == 8
# Deduplicate by identifiers and separately identify references from screening.
with closing(sqlite3.connect(DB.resolve().as_uri() + "?mode=ro", uri=True)) as db:
    db.execute("PRAGMA query_only=1")
    original = {}
    for t in ("observations", "frozen_observations", "source_review_registry", "sources"):
        cols = "source_id,source_urls_json" if t == "sources" else "study_id,source_id,source_url"
        original[t] = [str(x).lower() for x in db.execute(f"select {cols} from {t}")]
layers = {}
for r in read(RUN / "artifacts.csv"):
    path = RUN / r["path"]
    if r["task"] in list("ABCDEF") and r["path"].endswith(".csv") and r["nrows"]:
        assert dig(path.read_bytes()) == r["sha256"]
        layers[r["path"]] = path.read_text(encoding="utf-8-sig").lower()
log = []
for study in sorted(
    {r["study"] for r in data} | {"10.1084/jem.183.1.119", "10.1016/j.bbapap.2019.140281"}
):
    pmc = next(r["pmcid"] for r in overview if r["study"] == study).lower()

    def match(s, study=study, pmc=pmc):
        return study in s or bool(pmc and pmc in s)

    layerhits = sorted(layer for layer, s in layers.items() if match(s))
    result = {k: sum(match(s) for s in vs) for k, vs in original.items()}
    considered = [r for r in data if r["study"] == study]
    old = sum(bool(r["old_id"]) for r in considered)
    if considered and not old:
        assert not (result["observations"] or result["frozen_observations"])
        assert not any(
            layer in layerhits
            for layer in (
                "A/registry.csv",
                "A/support.csv",
                "B/recovery_stages.csv",
                "C/alkaline_readouts.csv",
                "D/transcription.csv",
                "D/extension.csv",
                "E/camsol_local.csv",
                "F/mixtures.csv",
            )
        )
    log.append(
        dict(
            study=study,
            pmcid=pmc.upper(),
            **result,
            layers="|".join(layerhits),
            old_rows=old,
            new_rows=len(considered) - old,
        )
    )
# The two C groups are exact replays, identifier changes alone do not count as additions.
for r in data:
    if not r["old_id"]:
        continue
    old = next(x for x in prior if x["readout_id"] == r["old_id"])
    assert all(old[k] == r[k] for k in ("study", "material", "method", "endpoint", "value", "unit"))
    assert old["source_locator"] == r["locator"]
groups = defaultdict(list)
for r in data:
    if r["stage"] == "baseline":
        continue
    signature = tuple(
        r[k]
        for k in (
            "study",
            "material",
            "method",
            "endpoint",
            "stage",
            "unit",
            "denominator",
            "temp_c",
            "hours",
            "return_ph",
            "context_id",
        )
    )
    groups[signature].append(r)
sets = []
for k, L in groups.items():
    r = L[0]
    phs = sorted({float(x["ph"]) for x in L if x["ph"] != "" and float(x["ph"]) >= 8})
    allowed = len(phs) >= 2 and all(
        str(x["temp_c"]) and str(x["hours"]) and x["denominator"] for x in L
    )
    exact = allowed and all(x["quality"] == "exact" for x in L)
    entity = allowed and all(x["identity"] in ("chain", "entity") for x in L)
    admitted = exact and entity and all(x["rights"] == "open" for x in L)
    scope = "single_or_incomplete"
    if allowed:
        scope = "strict" if admitted else ("figure_only" if entity else "mixture_only")
    sets.append(
        dict(
            study=k[0],
            material=k[1],
            method=k[2],
            endpoint=k[3],
            stage=k[4],
            context_id=k[-1],
            record_ids="|".join(x["record_id"] for x in L),
            ph_count=len(phs),
            points=len(L),
            matched=int(allowed),
            entity=int(entity),
            exact=int(exact),
            scope=scope,
            admitted=int(admitted),
            reason=r["reason"],
        )
    )
counts = Counter(x["scope"] for x in sets)
assert counts["strict"] == 0 and counts["figure_only"] == 3 and counts["mixture_only"] == 6
new = [x for x in data if not x["old_id"]]
assert len(new) == 37 and len([x for x in new if x["stage"] == "baseline"]) == 6
audit = dict(
    index_hits=len(hits),
    unique_pmcids=len(ids),
    other_index_rows=sum(not r["pmcid"] for r in hits),
    xml_checked=len(docs),
    source_review=len(overview),
    manual_reviews=len(notes),
    prior_layers=len(layers),
    db_tables={k: len(v) for k, v in original.items()},
    exchange=len(data),
    old_rows=len(data) - len(new),
    new_rows=len(new),
    new_baseline=6,
    new_nonbaseline=31,
    new_quality=dict(Counter(x["quality"] for x in new)),
    new_rights=dict(Counter(x["rights"] for x in new)),
    group_scope=dict(counts),
    strict_gradients=0,
    figure_url=fig_url,
    figure_sha256=fig_hash,
    table_key="study+locator+material+arm+endpoint",
)
for name, rows0 in [
    ("observations.csv", data),
    ("readout_detail.csv", details),
    ("source_review.csv", overview),
    ("comparisons.csv", sets),
    ("overlap.csv", log),
]:
    write(name, rows0)
assert list(read(OUT / "observations.csv")[0]) == exchange
(OUT / "audit.json").write_text(json.dumps(audit, ensure_ascii=False, indent=2) + "\n")
print(json.dumps(audit, ensure_ascii=False))
if (OUT / "README.md").exists():
    files = [
        "checks.py",
        "README.md",
        "audit.json",
        "comparisons.csv",
        "figure_centres.csv",
        "gradient.py",
        "observations.csv",
        "overlap.csv",
        "queries.csv",
        "query_ids.csv",
        "readout_detail.csv",
        "source_review.csv",
        "xml_manifest.csv",
    ]
    summary = dict(
        task="gradient",
        status="ready",
        as_of="2026-12-30",
        files=files,
        local_only=["observations.csv", "readout_detail.csv", "figure_centres.csv"],
        sha256={f: dig((OUT / f).read_bytes()) for f in files},
        checks=[
            "21 Europe PMC queries, 760 index rows, 623 unique PMCID",
            "60 candidate XML plus 2 routed",
            "16 prior C readings including 5 condition candidates",
            "53 rows, 37 additions including 6 controls",
            "3 matched figure-only groups; 6 mixture endpoint groups; 0 strict",
            "A-F manifest digests and original read-only SQLite identifiers cross-checked",
        ],
        open_items=[
            "Collagen is a figure estimate. Time starts at monitoring.",
            "No full assayed chain. Stock pH and unresolved contexts are excluded.",
            "BY-NC-ND and source-specific restrictions retained. Review not exhaustive.",
        ],
    )
    (OUT / "handoff.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n")
