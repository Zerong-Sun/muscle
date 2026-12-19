"""Offline v0.8 reading room. Keep acquisition batch and decision provenance separate."""

import csv
import hashlib
import importlib.util
import os
import re
from collections import Counter, defaultdict
from html import escape
from pathlib import Path
from urllib.parse import quote

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SRC = ROOT / "properties/sources"
LIT = SRC / "v6_literature"
EXT = SRC / "v8_external"
GROUPS = {
    "chem": "抗体化学与功能",
    "form": "制剂与压力",
    "enz": "工业酶",
    "history": "处理历史与模拟",
}
STATE = {
    "external_time": "新增 · 结合时间序列",
    "external_heat": "新增 · 热稳定性表",
    "extracted": "补证后已取数",
    "graph": "补证后仍需读图",
    "unresolved": "补证后资料仍缺",
    "external_graph": "新增 · 结合曲线估读",
    "external_other": "新增 · 其他证据",
    "incompatible": "补证后不匹配",
    "previous": "v0.7 已取数",
    "context": "背景参考",
    "excluded": "v0.7 排除",
    "paired": "v0.6 化学与功能",
    "physics": "v0.6 物性实测",
    "md_series": "v0.6 模拟读数",
    "reserved": "保留组",
}
QUANT = (
    "external_time",
    "external_heat",
    "extracted",
    "previous",
    "paired",
    "physics",
    "md_series",
)
BATCHES = {
    "v6": (LIT, "20261218", "原有", 171, 244),
    "v8": (EXT, "20261218v8", "本期新增", 43, 39),
}


def load(file):
    with file.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def link(path, label):
    if not path.is_file() or not path.resolve().is_relative_to(ROOT):
        raise ValueError(path)
    return f'<a href="{quote(os.path.relpath(path, HERE))}">{escape(label)}</a>'


def template():
    spec = importlib.util.spec_from_file_location("library_v6", HERE.parent / "v6/library.py")
    lib = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lib)
    lib.HERE = HERE
    return lib


def decisions(files, allowed):
    result = {}
    for path in files:
        for row in load(path):
            pm = row["pmcid"]
            if pm in result or row["decision"] not in allowed:
                raise ValueError((path, pm))
            if any(not row[k].strip() for k in ("evidence_zh", "gap_zh", "locator")):
                raise ValueError((path, pm, "incomplete decision"))
            result[pm] = row
    return result


def inventory():
    original = decisions(
        [SRC / f"v7_{g}/review.csv" for g in GROUPS],
        {"candidate", "context", "excluded", "extracted"},
    )
    reviewed = decisions(
        [SRC / f"v8_{g}/review.csv" for g in GROUPS if g != "history"],
        {"extracted", "graph", "incompatible", "unresolved"},
    )
    extra = decisions([EXT / "review.csv"], {s for s in STATE if s.startswith("external_")})
    assert len(reviewed) == 67 and set(reviewed) == {
        p for p, r in original.items() if r["decision"] == "candidate"
    }
    for r in original.values():
        if r["decision"] == "extracted":
            r["decision"] = "previous"
    original.update(reviewed)
    physics = {r["pmcid"] for r in load(LIT / "physics.csv")}
    papers = []
    docs = defaultdict(list)
    for batch, (folder, stamp, _, n, supp) in BATCHES.items():
        part = load(folder / "papers.csv")
        assets = load(folder / "documents.csv")
        ids = {r["pmcid"] for r in part}
        assert len(part) == len(ids) == n and {a["pmcid"] for a in assets} == ids
        assert len(assets) == n + supp and sum(a["kind"] == "supplement" for a in assets) == supp
        if batch == "v6":
            assert (
                set(original)
                == {r["pmcid"] for r in part if r["review_status"] == "indexed"} - physics
            )
        else:
            assert set(extra) == ids and all(r["partition"] == "open" for r in part)
        for a in assets:
            docs[a["pmcid"]].append(a)
        for r in part:
            pm = r["pmcid"]
            r["batch"] = batch
            r["stamp"] = stamp
            info = (extra if batch == "v8" else original).get(pm)
            if info:
                r["review_status"] = info["decision"]
            elif pm in physics:
                r["review_status"] = "physics"
            r["info"] = info
            papers.append(r)
    for field in ("pmcid", "pmid", "doi"):
        ids = {p[field].strip().lower() for p in papers}
        assert len(ids) == len(papers) and "" not in ids
    assert sum(r["review_status"] == "reserved" for r in papers) == 4
    return papers, docs


def graphics(open_ids):
    images = defaultdict(list)
    for g, name in [
        ("chem", "figures"),
        ("form", "figures"),
        ("enz", "graphics"),
        ("external", "figures"),
    ]:
        for rec in load(SRC / f"v8_{g}/{name}.csv"):
            pm = rec["pmcid"]
            path = ROOT / rec["local_file"]
            if (
                not path.resolve().is_relative_to(ROOT / "outputs/properties/v8")
                or pm not in open_ids
            ):
                raise ValueError((pm, path))
            if hashlib.sha256(path.read_bytes()).hexdigest() != rec["sha256"]:
                raise ValueError(path)
            images[pm].append(path)
    return images


def item(lib, r, docs, images):
    pm = r["pmcid"]
    status = r["review_status"]
    closed = r["partition"] == "reserved"
    if closed != (status == "reserved") or r["partition"] not in ("reserved", "open"):
        raise ValueError(pm)
    (main,) = [d for d in docs if d["kind"] == "article"]
    supp = [d for d in docs if d["kind"] == "supplement"]
    if len(supp) != int(r["n_supplements"]) or len(docs) != len(supp) + 1:
        raise ValueError(pm)
    if r["url"] != f"https://pmc.ncbi.nlm.nih.gov/articles/{pm}/":
        raise ValueError(pm)
    folder = (
        ROOT / "outputs/properties" / r["batch"] / "documents" / r["stamp"] / r["partition"] / pm
    )
    for doc in docs:
        if not (ROOT / doc["local_file"]).resolve().is_relative_to(folder.resolve()):
            raise ValueError(pm)
    aliases = " ".join(v for k, v in lib.ALIASES.items() if re.search(k, r["title"], re.I))
    aliases += " " + {"md": "MD", "paired": "Tm", "ph_tm": "pH Tm", "storage": "储存"}.get(
        r["topic"], ""
    )
    if status in QUANT:
        aliases += " 定量"
    citation = re.split(r"\s+doi\s*:", r["citation"], flags=re.I)[0]
    license_name = r["license_code"].replace("check_article", "许可见原文")
    label = BATCHES[r["batch"]][2] + " · " + STATE[status]
    if status.startswith("external_"):
        label = STATE[status]
    note = ""
    if r["info"]:
        info = r["info"]
        note = (
            f'<div class="evidence"><p>{escape(info["evidence_zh"])}</p>'
            f'<p class="gap">{escape(info["gap_zh"])}</p>'
            f'<p class="where">核查位置　{escape(info["locator"])}</p></div>'
        )
    elif not closed:
        path, text = {
            "paired": (SRC / "v6_chemistry/panels.tsv", "化学与功能按处理组配对。"),
            "physics": (LIT / "physics.csv", "混合物的处理顺序与物性实测。"),
            "md_series": (LIT / "md_check.csv", "分子动力学模拟的时间点不能当成独立实验。"),
        }[status]
        note = f'<div class="evidence">{text} {link(path, "核查表")}</div>'
    if closed:
        if note or images:
            raise ValueError(pm)
        links = "<span>仅展示题录，原件和补充材料已封存。</span>"
    else:
        links = (
            f'<a href="{escape(r["url"])}" target="_blank" rel="noopener noreferrer">阅读原文 ↗</a>'
            + lib.local(main, "下载本地 XML")
        )
        if supp:
            parts = []
            for d in supp:
                size = int(d["size"])
                unit = f"{size / 1048576:.1f} MiB" if size >= 1048576 else f"{size / 1024:.1f} KiB"
                parts.append(f"<li>{lib.local(d, d['filename'])} <small>{unit}</small></li>")
            links += f'<details class="supp"><summary>补充材料（{len(supp)}）</summary>'
            links += "<ul>" + "".join(parts) + "</ul></details>"
        else:
            links += "<span>未收录补充文件</span>"
        if images:
            parts = [f"<li>{link(p, p.name)}</li>" for p in images]
            links += f'<details class="figs"><summary>核查原图（{len(images)}）</summary>'
            links += "<ul>" + "".join(parts) + "</ul></details>"
    return f"""
<article id="{escape(pm)}" data-topic="{escape(r["topic"])}" data-status="{status}"
 data-batch="{r["batch"]}" data-supp="{int(bool(supp))}" data-extra="{escape(aliases)}">
 <div class="labels"><b>{escape(r["topic_zh"])}</b><span>{escape(label)}</span></div>
 <h3 lang="en">{escape(r["title"])}</h3>
 <p class="meta">{escape(citation)} · {escape(license_name)}<br>{escape(pm)}
 · PMID {escape(r["pmid"])} · DOI {escape(r["doi"])}</p>
 {note}<div class="links">{links}</div>
</article>"""


def build():
    lib = template()
    papers, docs = inventory()
    images = graphics({r["pmcid"] for r in papers if r["partition"] == "open"})
    count = Counter(r["review_status"] for r in papers)
    topics = Counter((r["topic"], r["topic_zh"]) for r in papers)
    rows = []
    for r in sorted(
        papers,
        key=lambda p: (list(STATE).index(p["review_status"]), p["topic"], p["title"].lower()),
    ):
        pm = r["pmcid"]
        html = item(lib, r, docs[pm], images.get(pm, []))
        if r["partition"] == "reserved" and "href=" in html:
            raise ValueError(pm)
        rows.append(html)
    sources = []
    paths = [
        (HERE / "README.md", "本期报告"),
        (HERE / "protocol.md", "复验方案"),
        (HERE / "scores.csv", "复验结果"),
        (HERE / "followup.csv", "待核记录"),
        (HERE.parent / "v7/library.html", "v0.7 文献库"),
        (HERE.parent / "v6/library.html", "v0.6 文献库"),
        (LIT / "papers.csv", "原有题录"),
        (LIT / "documents.csv", "原有文件清单"),
        (EXT / "papers.csv", "本期新增题录"),
        (EXT / "documents.csv", "新增文件清单"),
        (EXT / "review.csv", "新增文献复核"),
        (EXT / "README.md", "外部证据说明"),
        (EXT / "figures.csv", "外部热稳定性原图"),
        (HERE / "audit.ipynb", "独立误差复算"),
        (HERE / "library.py", "页面生成程序"),
    ]
    for g, title in GROUPS.items():
        paths.append((SRC / f"v7_{g}/review.csv", "v0.7 " + title + "判读表"))
        if g != "history":
            sub = SRC / f"v8_{g}"
            paths.extend(
                [
                    (sub / "README.md", title + "说明"),
                    (sub / "review.csv", title + "复核表"),
                    (sub / ("graphics.csv" if g == "enz" else "figures.csv"), title + "原图清单"),
                ]
            )
    for path, label in paths:
        if path.is_file():
            sources.append(link(path, label))
    page = lib.PAGE
    quant = sum(count[key] for key in QUANT)
    replacements = {
        "蛋白质物性研究论文库": "蛋白质物性文献核查目录",
        "文献与补充材料": "原文、补充材料与核查记录",
        "核查状态仅表示指定读数已核对。是否适合训练，仍需逐项审查材料、方法与条件。": (
            "可按收录批次筛选。已取数包含辅助测量、估读和待隔离记录，实际纳入范围见复验结果。"
        ),
        "输入氧化、高压或英文词组": "输入单体、半衰期、压力或英文词组",
        "可输入中文关键词、英文标题、DOI、PMID 或 PMCID": (
            "检索结论、局限、图表位置、题名、DOI、PMID 或 PMCID"
        ),
        "优先显示已核查论文": "优先显示新增时间序列与热稳定性论文",
        "中文检索采用研究主题和部分英文题名的中文别称。": "中文检索包含核查内容、主题和题名别称。",
        "定量核查区分化学与功能、物性实测和分子动力学模拟，三类分别统计。": (
            "原有 171 篇包括本次进一步复核的 67 篇。按首次收录时间划分批次。"
        ),
        "本页只展示文献和文件目录。": "原图单独列示，未计入补充材料。",
        "a.dataset.extra));": (
            "a.dataset.extra+' '+(a.querySelector('.evidence')?.textContent||'')));"
        ),
        "['paired','md_series','physics']": str(list(QUANT)),
        '<option value="quant">定量已核查</option>': (
            f'<option value="quant">各期已取数（{quant}）</option>'
        ),
        '<div class="filters">': (
            '<div class="filters"><label>收录批次<select id="batch">'
            '<option value="">全部批次</option><option value="v8">本期新增（43）</option>'
            '<option value="v6">原有（171）</option></select></label>'
        ),
        "review=one('review');": "review=one('review'), batch=one('batch');",
        "const match=(!topic.value": (
            "const match=(!batch.value||s.batch===batch.value)&&(!topic.value"
        ),
        "[topic,files,review]": "[topic,files,review,batch]",
        "[query,topic,files,review]": "[query,topic,files,review,batch]",
        "</style>": """.evidence{overflow-wrap:anywhere;margin:15px 0}
.evidence p{margin:0 0 8px}.where{font-size:14px;color:var(--muted)}
.gap{color:var(--muted);border-left:2px solid var(--line);padding-left:12px}
.evidence a{font-size:15px}.filters{grid-template-columns:repeat(2,minmax(0,1fr))}
.figs[open]{width:100%}.figs summary{color:var(--red)}
.figs ul{padding-left:20px;margin:4px 0;overflow-wrap:anywhere}.figs li{padding:4px 0}
@media(max-width:600px){.filters{grid-template-columns:1fr}.filters select{width:100%}}
</style>""",
    }
    for old, new in replacements.items():
        if old not in page:
            raise ValueError("v6 template mismatch " + old)
        page = page.replace(old, new)
    fields = {
        "DATE": "2026.12.18 · v0.8",
        "SUMMARY": (
            f"共收录 {len(papers)} 篇论文。本期新增 43 篇，"
            f"其中 {count['external_time']} 篇提供结合时间序列，"
            f"{count['external_heat']} 篇提取了热稳定性读数。另复核上期待补证的 67 篇，"
            f"从中新增取数 {count['extracted']} 篇。"
        ),
        "PROVENANCE": (
            f"截至 2026 年 12 月 18 日，两批主清单共 214 份原文 XML 和 283 份补充文件。"
            f"其中 4 份原文和 1 份补充文件已封存，本页只显示题录。"
            f"另列 {len(images)} 篇论文的 {sum(map(len, images.values()))} 份核查图件。"
        ),
        "TOPICS": "".join(
            f'<option value="{escape(k)}">{escape(v)}（{n}）</option>'
            for (k, v), n in topics.most_common()
        ),
        "STATES": "".join(
            f'<option value="{k}">{v}（{count[k]}）</option>' for k, v in STATE.items()
        ),
        "ITEMS": "".join(rows),
        "LINKS": " · ".join(sources),
    }
    print(count)
    return re.sub(r"@@([A-Z]+)@@", lambda m: fields[m[1]], page)


if __name__ == "__main__":
    (HERE / "library.html").write_text(build(), encoding="utf-8")
