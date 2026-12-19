"""v0.10 offline reading room, using the prior inventory and article renderer."""

import hashlib
import importlib.util
import re
from collections import Counter
from html import escape
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SRC = ROOT / "properties/sources"
EXT = SRC / "v10_external"
PREVIOUS = ROOT / "evaluations/2026-12-18"
OLD = HERE.parent / "v9"
NEW = {
    "external_main10": "v0.10 · 主比较",
    "external_check10": "v0.10 · 补充核查",
    "external_other10": "v0.10 · 其他证据",
}
ROLES = {
    "cross": "跨研究复验",
    "negative": "负结果核查",
    "temperature": "跨温度配对",
    "ph": "恒温跨 pH 配对",
    "fair": "历史模型比较",
}


def use_cases(v):
    return {
        "cross": {r["pmcid"] for r in v.load(HERE / "cases.csv")},
        "negative": {
            r["pmcid"]
            for table in ("summary", "extra")
            for r in v.load(SRC / f"v10_negative/{table}.csv")
        },
        **{
            axis: {
                r["pmcid"]
                for r in v.load(SRC / "v10_paired/studies.csv")
                if r["axis"] == axis and int(r["n_pairs"]) > 0
            }
            for axis in ("temperature", "ph")
        },
        "fair": {
            r["pmcid"]
            for f in ("v10_fair/direct.csv", "v10_external/pass.csv")
            for r in v.load(SRC / f)
        },
    }


def previous():
    spec = importlib.util.spec_from_file_location("library_v9", OLD / "library.py")
    lib = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lib)
    return lib


def inventory(old, v):
    papers, docs, graphics = old.inventory(v)
    open_ids = {r["pmcid"] for r in papers if r["partition"] == "open"}
    new = v.load(EXT / "papers.csv")
    extras = v.load(EXT / "documents.csv")
    ids = {p["pmcid"] for p in new}
    assert len(new) == len(ids) == 25 and not ids.intersection(docs)
    assert {a["pmcid"] for a in extras} == ids
    assert all(p["partition"] == "open" for p in new)
    indexed = EXT / "review.csv"
    notes = v.decisions([indexed], NEW) if indexed.exists() else {}
    if indexed.exists() and set(notes) != ids:
        raise ValueError("incomplete v0.10 review")
    for doc in extras:
        target = (ROOT / doc["local_file"]).resolve()
        if not target.is_relative_to(ROOT / "outputs/properties/v10/documents"):
            raise ValueError(target)
        if (
            doc["status"] != "verified"
            or hashlib.sha256(target.read_bytes()).hexdigest() != doc["sha256"]
        ):
            raise ValueError(target)
        docs[doc["pmcid"]].append(doc)
    for p in new:
        pm = p["pmcid"]
        note = notes.get(
            pm,
            dict(
                decision="screened",
                evidence_zh="已归档原文。",
                gap_zh="本批判读尚未纳入目录。",
                locator="题录",
            ),
        )
        p.update(
            batch="v10", stamp="20261219v10", info=note, review_status=note["decision"], history=[]
        )
        papers.append(p)
    for field in ("pmcid", "pmid", "doi", "title"):
        keys = {re.sub(r"\W", "", p[field].casefold()) for p in papers}
        assert len(keys) == len(papers) and "" not in keys
    open_ids.update(ids)
    for file in [EXT / "figures.csv"]:
        for rec in v.load(file):
            pm = rec["pmcid"]
            f = ROOT / rec["local_file"]
            if pm not in open_ids or not f.resolve().is_relative_to(
                ROOT / "outputs/properties/v10"
            ):
                raise ValueError(pm)
            if hashlib.sha256(f.read_bytes()).hexdigest() != rec["sha256"]:
                raise ValueError(f)
            if f not in graphics[pm]:
                graphics[pm].append(f)
    return papers, docs, graphics


def sources(v):
    sections = {
        "本轮核查": [
            (HERE / "README.md", "阶段报告"),
            (HERE / "protocol.md", "复验方案"),
            (HERE / "scores.csv", "误差汇总"),
            (HERE / "contrasts.csv", "方法差异"),
            (HERE / "transport_plan.md", "跨条件复验方案"),
            (HERE / "transport.csv", "跨条件复验"),
            (HERE / "cases.csv", "比较样本"),
            (HERE / "groups.csv", "来源分组"),
            (HERE / "omissions.csv", "剔除检查"),
            (OLD / "followup.csv", "上轮冲突清单"),
            (HERE / "audit.ipynb", "复算笔记"),
            (HERE / "library.py", "目录程序"),
        ],
        "本轮原件": [
            (EXT / "papers.csv", "题录"),
            (EXT / "documents.csv", "原件及校验值"),
            (EXT / "queries.csv", "检索式"),
            (EXT / "review.csv", "逐篇判读"),
            (EXT / "quarantine.csv", "未计入的文件"),
            (EXT / "formats.csv", "附件格式"),
            (EXT / "thermal.csv", "热失活来源"),
            (EXT / "figures.csv", "核查图来源"),
            (EXT / "screen.csv", "入库筛查"),
        ],
        "本轮取数": [
            (SRC / "v10_external/README.md", "新增资料"),
            (SRC / "v10_negative/README.md", "负结果核查"),
            (SRC / "v10_negative/summary.csv", "负结果来源"),
            (SRC / "v10_negative/comparisons.csv", "负结果明细"),
            (SRC / "v10_negative/extra.csv", "其他读数"),
            (SRC / "v10_paired/README.md", "同材料跨环境"),
            (SRC / "v10_paired/studies.csv", "跨条件覆盖"),
            (SRC / "v10_paired/pairs.csv", "同参照配对"),
            (SRC / "v10_fair/README.md", "历史模型温差比较"),
            (EXT / "pass.csv", "历史模型定时残活方向"),
            (SRC / "v10_fair/direct.csv", "同单位误差"),
            (SRC / "v10_fair/ranks.csv", "秩相关"),
        ],
        "历次资料": [(OLD / "library.html", "v0.9 文献库")]
        + [(PREVIOUS / f"v{i}/library.html", f"v0.{i} 文献库") for i in (8, 7, 6)],
        "历次原件": [
            (SRC / "v9_external/papers.csv", "v0.9 题录"),
            (SRC / "v9_external/documents.csv", "v0.9 文件"),
            (SRC / "v9_external/review.csv", "v0.9 新增判读"),
            (SRC / "v9_form/figures.csv", "v0.9 原图"),
            (v.LIT / "papers.csv", "v0.6 题录"),
            (v.LIT / "documents.csv", "v0.6 文件"),
            (v.EXT / "papers.csv", "v0.8 题录"),
            (v.EXT / "documents.csv", "v0.8 文件"),
            (v.EXT / "review.csv", "v0.8 新增判读"),
            (v.EXT / "figures.csv", "v0.8 热转变原图"),
        ],
    }
    for group, name in v.GROUPS.items():
        sections["历次原件"].append((SRC / f"v7_{group}/review.csv", "v0.7 " + name))
        if group == "history":
            continue
        folder = SRC / f"v8_{group}"
        sections["历次原件"].extend(
            [
                (folder / "review.csv", "v0.8 " + name),
                (
                    folder / ("graphics.csv" if group == "enz" else "figures.csv"),
                    "v0.8 " + name + "原图",
                ),
            ]
        )
    return "</p><p>".join(
        title + "　" + " · ".join(v.link(path, label) for path, label in pairs if path.is_file())
        for title, pairs in sections.items()
    )


def build():
    old = previous()
    v = old.previous()
    template = v.template()
    papers, docs, images = inventory(old, v)
    roles = use_cases(v)
    assert set.union(*roles.values()) <= {p["pmcid"] for p in papers if p["partition"] == "open"}
    state = {
        **NEW,
        **old.NEW,
        **old.DECISIONS,
        "screened": "本期判读待更新",
        "extracted8": "v0.8 · 补到读数",
        **{
            k: label.replace("新增 ·", "v0.8 ·")
            for k, label in v.STATE.items()
            if k not in ("extracted", "graph", "unresolved")
        },
    }
    count = Counter(p["review_status"] for p in papers)
    batch = Counter(p["batch"] for p in papers)
    topics = Counter((p["topic"], p["topic_zh"]) for p in papers)
    total = sum(int(p["n_supplements"]) for p in papers)
    extra = sum(int(p["n_supplements"]) for p in papers if p["batch"] == "v10")
    reserved = [p for p in papers if p["partition"] == "reserved"]
    assert len(reserved) == count["conflict"] == 4
    assert len(papers) == 288 and total == 413 and extra == 33
    # Reuse v8 HTML helpers without writing earlier versions.
    v.HERE = template.HERE = HERE
    v.STATE = state
    v.QUANT = (*v.QUANT, "external_graph", "extracted8", "external_main", "external_main10")
    v.BATCHES = {
        "v6": (v.LIT, "20261218", "首批"),
        "v8": (v.EXT, "20261218v8", "第二批"),
        "v9": (old.EXT, "20261219v9", "第三批"),
        "v10": (EXT, "20261219v10", "本期"),
    }
    quarantine = Counter(
        r["pmcid"] for base in (old.EXT, EXT) for r in v.load(base / "quarantine.csv")
    )
    items = []
    for r in sorted(
        papers,
        key=lambda r: (list(state).index(r["review_status"]), r["topic"], r["title"].lower()),
    ):
        pm = r["pmcid"]
        render = v.item(template, r, docs[pm], images.get(pm, []))
        names = [k for k in ROLES if pm in roles[k]]
        render = render.replace("<article ", f'<article data-use="{" ".join(names)}" ', 1)
        if names:
            use = " · ".join(ROLES[k] for k in names)
            if "fair" in names:
                use += "（定时残活方向）" if pm == "PMC13042536" else "（热转变温差）"
            render = render.replace(
                '<div class="links">',
                f'<p class="description usage">本轮用途　{use}</p><div class="links">',
            )
        if r["history"]:
            prior = "".join(
                f"<p><b>{version}</b>　{escape(n['evidence_zh'])}{escape(n['gap_zh'])}"
                f"<br><small>{escape(n['locator'])}</small></p>"
                for version, n in r["history"]
            )
            render = render.replace(
                '<div class="links">',
                f'<details class="past"><summary>查看此前判读</summary>{prior}</details>'
                '<div class="links">',
            )
        if pm in quarantine:
            render = render.replace(
                '<div class="links">',
                f'<p class="description">另有 {quarantine[pm]} 个文件未通过校验，'
                '未计入附件。</p><div class="links">',
            )
        if r["partition"] == "reserved" and ("href=" in render or r["history"]):
            raise ValueError(pm)
        items.append(render)
    page = template.PAGE
    batch_options = "".join(
        f'<option value="{b}">{s}（{batch[b]}）</option>'
        for b, s in [
            ("v10", "v0.10 新增"),
            ("v9", "v0.9 新增"),
            ("v8", "v0.8 新增"),
            ("v6", "v0.6 首批"),
        ]
    )
    quant = sum(count[s] for s in v.QUANT)
    use_options = "".join(
        f'<option value="{k}">{title}（{len(roles[k])}）</option>' for k, title in ROLES.items()
    )
    top = max(len(ids) for ids in roles.values())
    coverage = "".join(
        f'<button type="button" data-filter="{k}"><span>{name}</span>'
        f'<span class="line"><i style="width:{len(roles[k]) / top:.3%}"></i></span>'
        f"<b>{len(roles[k])} 篇</b></button>"
        for k, name in ROLES.items()
    )
    replacements = {
        "</header>": (
            '<details class="coverage"><summary>各用途收录了多少篇论文</summary>'
            '<p class="description">选择一行，仅显示该用途的论文。来源见本轮取数与复验结果。</p>'
            + coverage
            + "</details></header>"
        ),
        "function filter(){": (
            "document.querySelectorAll('.coverage button').forEach(b=>b.onclick=()=>{"
            "one('clear').click();purpose.value=b.dataset.filter;changed();"
            "one('results').querySelector('details').open=true;"
            "one('results').scrollIntoView();});function filter(){"
        ),
        "蛋白质物性研究论文库": "蛋白质物性文献核查目录",
        "文献与补充材料": "原文、补充材料与核查记录",
        "核查状态仅表示指定读数已核对。是否适合训练，仍需逐项审查材料、方法与条件。": (
            "按本轮用途检索四项研究问题。同一篇可能用于多项核查，计数有重叠。"
            "跨环境筛选只显示能按同一参照配对的论文。负结果核查包括排除项。"
        ),
        "输入氧化、高压或英文词组": "输入单体、半衰期、压力或英文词组",
        "可输入中文关键词、英文标题、DOI、PMID 或 PMCID": (
            "检索结论、局限、图表位置、题名、DOI、PMID 或 PMCID"
        ),
        "优先显示已核查论文": (
            "优先显示本期新增论文" if count["screened"] else "优先显示本期主比较与补充核查"
        ),
        "中文检索采用研究主题和部分英文题名的中文别称。": "中文检索包含核查内容、主题和题名别称。",
        "定量核查区分化学与功能、物性实测和分子动力学模拟，三类分别统计。": (
            "收录批次按首次入库时间划分。核查状态按最新判读统计，旧判读可在文献条目中展开。"
        ),
        "本页只展示文献和文件目录。": "原图单独列示，未计入补充材料。",
        "a.dataset.extra));": (
            "a.dataset.extra+' '+(a.querySelector('.evidence')?.textContent||'')"
            "+' '+(a.querySelector('.past')?.textContent||'')"
            "+' '+(a.querySelector('.usage')?.textContent||'')));"
        ),
        "['paired','md_series','physics']": str(list(v.QUANT)),
        '<option value="quant">定量已核查</option>': (
            f'<option value="quant">各期已取数（{quant}）</option>'
        ),
        '<div class="filters">': (
            '<div class="filters"><label class="purpose">本轮用途<select id="purpose">'
            f'<option value="">全部用途</option>{use_options}</select></label>'
            '<label>收录批次<select id="batch">'
            f'<option value="">全部批次</option>{batch_options}</select></label>'
        ),
        "review=one('review');": "review=one('review'),batch=one('batch'),purpose=one('purpose');",
        "const match=(!topic.value": (
            "const match=(!purpose.value||s.use.split(' ').includes(purpose.value))"
            "&&(!batch.value||s.batch===batch.value)&&(!topic.value"
        ),
        "[topic,files,review]": "[topic,files,review,batch,purpose]",
        "[query,topic,files,review]": "[query,topic,files,review,batch,purpose]",
        "</style>": """.coverage{list-style:none;margin:12px 0;color:var(--muted)}
.coverage summary{color:var(--red);font-size:15px}
.coverage button{display:grid;grid-template-columns:9em 1fr 4em;width:100%;text-align:left;
align-items:center;padding:3px 0;color:var(--ink)}
.coverage .line{height:6px;background:var(--line)}.coverage i{display:block;height:6px;
background:var(--muted)}.coverage button:is(:hover,:focus) i{background:var(--red)}
.coverage b{font-weight:500;text-align:right;font-variant-numeric:tabular-nums}
.coverage p{margin:10px 0}.purpose{grid-column:1/-1}.usage{margin:12px 0}
.evidence{overflow-wrap:anywhere;margin:15px 0}
.evidence p{margin:0 0 8px}.where{font-size:14px;color:var(--muted)}
.gap{color:var(--muted);border-left:2px solid var(--line);padding-left:12px}
.evidence a{font-size:15px}.filters{grid-template-columns:repeat(2,minmax(0,1fr))}
.past{font-size:15px;color:var(--muted);margin:8px 0 12px;overflow-wrap:anywhere}
.past summary{color:var(--red)}.past p{margin:6px 0}
.figs[open]{width:100%}.figs summary{color:var(--red)}
.figs ul{padding-left:20px;margin:4px 0;overflow-wrap:anywhere}.figs li{padding:4px 0}
@media(max-width:600px){.filters{grid-template-columns:1fr}.filters select{width:100%}}
</style>""",
    }
    for old, new in replacements.items():
        if old not in page:
            raise ValueError("v6 template mismatch " + old)
        page = page.replace(old, new)
    verdict = (
        "新增论文的判读尚未写入目录。"
        if count["screened"]
        else (
            f"本期有 {count['external_main10']} 篇进入主比较，"
            f"{count['external_check10']} 篇用于补充核查。"
        )
    )
    fields = {
        "DATE": "2026.12.19 · v0.10",
        "SUMMARY": (
            f"共收录 {len(papers)} 篇论文和 {total} 份补充文件。"
            f"本轮新增 {batch['v10']} 篇和 {extra} 份补充文件。{verdict}"
            f"旧文中仍有 {count['conflict']} 篇图文冲突待核。"
        ),
        "PROVENANCE": (
            f"截至 2026 年 12 月 19 日，四批主清单中有 {len(reserved)} 篇论文及 "
            f"{sum(int(p['n_supplements']) for p in reserved)} 份补充材料封存。"
            f"目录只展示其题录。另有 {len(images)} 篇论文的 "
            f"{sum(map(len, images.values()))} 份核查图件。未通过校验的文件未计入统计。"
        ),
        "TOPICS": "".join(
            f'<option value="{escape(k)}">{escape(t)}（{n}）</option>'
            for (k, t), n in topics.most_common()
        ),
        "STATES": "".join(
            f'<option value="{k}">{t}（{count[k]}）</option>' for k, t in state.items() if count[k]
        ),
        "ITEMS": "".join(items),
        "LINKS": sources(v),
    }
    print(count, batch, total, extra, sum(map(len, images.values())))
    return re.sub(r"@@([A-Z]+)@@", lambda m: fields[m[1]], page)


if __name__ == "__main__":
    (HERE / "library.html").write_text(build(), encoding="utf8")
