"""Standalone review index. Reuse the locked v6 HTML template and source-file checks."""

import csv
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
GROUPS = {
    "chem": "抗体化学与功能",
    "form": "配方与热稳定性",
    "enz": "工业酶",
    "history": "处理历史与模拟",
}
STATE = {
    "extracted": "本期已取数",
    "candidate": "待进一步核对",
    "context": "背景参考",
    "excluded": "本期排除",
    "paired": "上期化学与功能",
    "physics": "上期物性实测",
    "md_series": "上期模拟读数",
    "reserved": "保留组",
}


def load(file):
    with file.open(encoding="utf-8-sig", newline="") as fp:
        return list(csv.DictReader(fp))


def template():
    spec = importlib.util.spec_from_file_location("v6_library", HERE.parent / "v6/library.py")
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    old.STATE = STATE
    old.HERE = HERE
    return old


def source_link(path, label):
    if not path.is_file():
        raise ValueError(path)
    return f'<a href="{quote(os.path.relpath(path, HERE))}">{escape(label)}</a>'


def build():
    lib = template()
    papers = load(LIT / "papers.csv")
    files = defaultdict(list)
    for r in load(LIT / "documents.csv"):
        files[r["pmcid"]].append(r)
    physical = {i["pmcid"] for i in load(LIT / "physics.csv")}
    review = {}
    sources = []
    for group, title in GROUPS.items():
        f = SRC / f"v7_{group}" / "review.csv"
        sources.append(source_link(f, title + " review.csv"))
        for r in load(f):
            pm = r["pmcid"]
            if pm in review or r["decision"] not in (
                "extracted",
                "candidate",
                "context",
                "excluded",
            ):
                raise ValueError(pm)
            if not all(r[k].strip() for k in ("locator", "evidence_zh", "gap_zh")):
                raise ValueError(pm)
            review[pm] = r
    assert len(review) == 158 and len(papers) == len(files) == 171
    assert set(review) == {
        r["pmcid"]
        for r in papers
        if r["review_status"] == "indexed"
        and r["pmcid"] not in physical
        and r["partition"] == "open"
    }
    for r in papers:
        pm = r["pmcid"]
        r["batch"] = "20261218"
        if pm in review:
            r["review_status"] = review[pm]["decision"]
        if pm in physical:
            r["review_status"] = "physics"
    count = Counter(r["review_status"] for r in papers)
    assert (count["paired"], count["physics"], count["md_series"], count["reserved"]) == (
        7,
        1,
        1,
        4,
    )
    topics = Counter((r["topic"], r["topic_zh"]) for r in papers)
    rows = []
    for r in sorted(
        papers,
        key=lambda x: (list(STATE).index(x["review_status"]), x["topic"], x["title"].lower()),
    ):
        pm = r["pmcid"]
        item = lib.item(r, files[pm])
        if pm in review:
            result = review[pm]
            proof = (
                f'<div class="evidence"><p>{escape(result["evidence_zh"])}</p>'
                f'<p class="gap">{escape(result["gap_zh"])}</p>'
                f'<p class="where">核查位置　{escape(result["locator"])}</p></div>'
            )
            item = item.replace('<div class="links">', proof + '<div class="links">')
        elif r["partition"] == "open":
            if r["review_status"] == "paired":
                label = "上期核查化学与功能读数，材料和处理组详见配对表。"
                f = SRC / "v6_chemistry/panels.tsv"
            elif r["review_status"] == "physics":
                label = "上期核查混合物的处理顺序与物性实测。"
                f = LIT / "physics.csv"
            else:
                label = "上期核对模拟时间序列，单个时间点不作为独立实验。"
                f = LIT / "md_check.csv"
            details = f'<div class="evidence">{label} {source_link(f, "核查表")}</div>'
            item = item.replace('<div class="links">', details + '<div class="links">')
        elif "href=" in item:
            raise ValueError("reserved link")
        rows.append(item)
    for f, label in [
        (HERE / "README.md", "本轮报告"),
        (HERE / "review_queue.csv", "67 篇补证清单"),
        *((SRC / f"v7_{g}" / "README.md", t + "说明") for g, t in GROUPS.items()),
        (HERE.parent / "v6/library.html", "上期论文库"),
        (LIT / "papers.csv", "原始题录 papers.csv"),
        (LIT / "documents.csv", "文件清单 documents.csv"),
        (HERE / "library.py", "页面生成程序 library.py"),
    ]:
        if f.is_file():
            sources.append(source_link(f, label))
    page = lib.PAGE
    replacements = {
        "蛋白质物性研究论文库": "蛋白质物性文献核查目录",
        "文献与补充材料": "逐篇核查与补充材料",
        "核查状态仅表示指定读数已核对。是否适合训练，仍需逐项审查材料、方法与条件。": (
            "同一论文可能同时包含多个端点。取数状态只说明有记录入库，能否用于模型仍需查阅每项限制。"
        ),
        "输入氧化、高压或英文词组": "输入半衰期、处理顺序或英文词组",
        "可输入中文关键词、英文标题、DOI、PMID 或 PMCID": (
            "检索结论、局限、表图位置、标题、DOI、PMID 或 PMCID"
        ),
        "优先显示已核查论文": "优先显示本期已取数的论文",
        "中文检索采用研究主题和部分英文题名的中文别称。": "中文检索包含核查内容、主题和题名别称。",
        "定量核查区分化学与功能、物性实测和分子动力学模拟，三类分别统计。": (
            "本期排除与背景参考仅用于追踪筛选依据。"
        ),
        "本页只展示文献和文件目录。": "题录和附件沿用上期清单。",
        "a.dataset.extra));": (
            "a.dataset.extra+' '+(a.querySelector('.evidence')?.textContent||'')));"
        ),
        "['paired','md_series','physics']": "['extracted','paired','md_series','physics']",
        '<option value="quant">定量已核查</option>': (
            f'<option value="quant">两期已取数（{count["extracted"] + 9}）</option>'
        ),
        "</style>": """.evidence{overflow-wrap:anywhere;margin:15px 0}
.evidence p{margin:0 0 8px}.where{font-size:14px;color:var(--muted)}
.gap{color:var(--muted);border-left:2px solid var(--line);padding-left:12px}
.evidence a{font-size:15px}.filters{grid-template-columns:1.25fr 1fr 1.3fr}
@media(max-width:600px){.filters{grid-template-columns:1fr}.filters select{width:100%}}
</style>""",
    }
    for a, b in replacements.items():
        if a not in page:
            raise ValueError("v6 template mismatch " + a)
        page = page.replace(a, b)
    fields = {
        "DATE": "2026.12.18 · v0.7",
        "SUMMARY": (
            f"共收录 {len(papers)} 篇。本期复核 158 篇，已从 {count['extracted']} 篇提取读数，"
            f"{count['candidate']} 篇待进一步核对，{count['context']} 篇作背景参考，"
            f"{count['excluded']} 篇排除。另保留上期核查的 9 篇和 4 篇封存题录。"
        ),
        "PROVENANCE": (
            "截至 2026 年 12 月 18 日，主清单内有 171 份原文 XML 和 244 份补充文件。"
            "其中 4 份原文和 1 份补充文件已封存，本页仅显示其题录。"
        ),
        "TOPICS": "".join(
            f'<option value="{escape(k)}">{escape(v)}（{n}）</option>'
            for (k, v), n in topics.most_common()
        ),
        "STATES": "".join(
            f'<option value="{k}">{v}（{count[k]}）</option>' for k, v in STATE.items()
        ),
        "LINKS": " · ".join(sources),
        "ITEMS": "".join(rows),
    }
    print(count)
    return re.sub(r"@@([A-Z]+)@@", lambda m: fields[m[1]], page)


if __name__ == "__main__":
    (HERE / "library.html").write_text(build(), encoding="utf-8")
