"""Build a standalone Chinese reading index from the v6 citation and file manifests."""

import argparse
import csv
import os
import re
from collections import Counter, defaultdict
from datetime import datetime
from html import escape as e
from pathlib import Path
from urllib.parse import quote

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SOURCE = ROOT / "properties/sources/v6_literature"
STATE = {
    "paired": "化学与功能已核查",
    "physics": "物性实测已核查",
    "md_series": "模拟读数已核查",
    "indexed": "已建索引",
    "reserved": "保留组",
}
# Topic is supplied by the catalogue. Additional Chinese search terms come from
# English title matches only. Neither abstracts nor results are part of the HTML.
ALIASES = {
    r"antibod|mab\b": "抗体",
    r"deamidat": "脱酰胺 脱酰胺化",
    r"oxidati": "氧化",
    r"glycat": "糖化",
    r"isomeri[sz]": "异构化",
    r"aggregat": "聚集",
    r"bindin": "结合",
    r"glycosyla": "糖基化",
    r"formulation": "配方 制剂",
    r"spectromet|lc.ms": "质谱",
    r"therm|temperature|heat": "温度 热稳定",
    r"molecular dynamics|simulat": "分子动力学 模拟 MD",
    r"\bph\b|acidic|alkaline": "酸碱 pH",
    r"pressure": "压力 高压",
    r"stability|stable": "稳定性",
    r"lysozyme": "溶菌酶",
    r"galactosidase|lactase": "半乳糖苷酶 乳糖酶",
    r"lactoglobulin": "乳球蛋白",
    r"xylanase": "木聚糖酶",
    r"lipase": "脂肪酶",
    r"amylase": "淀粉酶",
    r"cellulase|endoglucanase": "纤维素酶",
    r"activity|activities": "活性",
}


def rows(name):
    with (SOURCE / name).open(encoding="utf-8-sig", newline="") as fp:
        return list(csv.DictReader(fp))


def link(path):
    if not path.is_file() or not path.resolve().is_relative_to(ROOT):
        raise ValueError(path)
    return quote(os.path.relpath(path, HERE).replace(os.sep, "/"))


def local(doc, label):
    path = ROOT / doc["local_file"]
    if doc["status"] != "verified" or path.stat().st_size != int(doc["size"]):
        raise ValueError(doc["filename"])
    return f'<a href="{link(path)}" download>{e(label)}</a>'


def item(r, docs):
    pm = r["pmcid"]
    status = r["review_status"]
    closed = r["partition"] == "reserved"
    if closed != (status == "reserved") or r["partition"] not in ("open", "reserved"):
        raise ValueError(pm)
    (main,) = (d for d in docs if d["kind"] == "article")
    supp = [d for d in docs if d["kind"] == "supplement"]
    if len(supp) != int(r["n_supplements"]) or len(supp) + 1 != len(docs):
        raise ValueError(pm)
    if r["url"] != f"https://pmc.ncbi.nlm.nih.gov/articles/{pm}/":
        raise ValueError(pm)
    for doc in docs:
        folder = ROOT / "outputs/properties/v6/documents" / r["batch"] / r["partition"] / pm
        if not (ROOT / doc["local_file"]).resolve().is_relative_to(folder.resolve()):
            raise ValueError("outside paper folder")
    title = r["title"]
    aliases = " ".join(v for k, v in ALIASES.items() if re.search(k, title, re.I))
    if r["topic"] == "md":
        aliases += " MD"
    if r["topic"] == "ph_tm":
        aliases += " pH Tm"
    if status in {"paired", "md_series", "physics"}:
        aliases += " 定量"
    citation = re.split(r"\s+doi\s*:", r["citation"], flags=re.I)[0]
    license_name = r["license_code"].replace("check_article", "许可见原文")
    label = STATE[status]
    meta = f"{pm} · PMID {r['pmid']} · DOI {r['doi']}"
    if closed:
        links = "<span>仅展示题录，原件和补充材料已封存。</span>"
    else:
        links = (
            f'<a href="{e(r["url"])}" target="_blank" rel="noopener noreferrer">阅读原文 ↗</a>'
            + local(main, "下载本地 XML")
        )
        if supp:
            entries = []
            for d in supp:
                size = int(d["size"])
                unit = f"{size / 1048576:.1f} MiB" if size >= 1048576 else f"{size / 1024:.1f} KiB"
                entries.append(f"<li>{local(d, d['filename'])} <small>{unit}</small></li>")
            links += f'<details class="supp"><summary>补充材料（{len(supp)}）</summary>'
            links += "<ul>" + "".join(entries) + "</ul></details>"
        else:
            links += "<span>未收录补充文件</span>"
    return f"""
<article id="{e(pm)}" data-topic="{e(r["topic"])}" data-status="{e(status)}"
 data-supp="{int(bool(supp))}" data-extra="{e(aliases)}">
 <div class="labels"><b>{e(r["topic_zh"])}</b><span>{e(label)}</span></div>
 <h3 lang="en">{e(title)}</h3>
 <p class="meta">{e(citation)} · {e(license_name)}<br>{e(meta)}</p>
 <div class="links">{links}</div>
</article>"""


PAGE = """<!doctype html>
<html lang="zh-CN"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="referrer" content="no-referrer">
<link rel="icon" href="data:,">
<title>蛋白质物性研究论文库 · 本地检索</title>
<style>
:root{--bg:#F5F6F9;--ink:#242633;--muted:#565E72;--line:#BDC1CD;--red:#A6473B;
--serif:"Songti SC","Source Han Serif SC","Noto Serif SC",serif;--sidebar:238px}
*{box-sizing:border-box}html{scroll-padding-top:55px}
body{margin:0;background:var(--bg);color:var(--ink);font:17px/1.75 "PingFang SC",
"Source Han Sans SC","Microsoft YaHei",system-ui,sans-serif}
main{margin-left:var(--sidebar);padding:66px 36px 70px}
.wrap{max-width:714px;margin:auto}
aside{width:var(--sidebar);position:fixed;top:0;left:0;bottom:0;padding:68px 24px 40px;
background:var(--bg);border-right:1px solid var(--line);overflow:auto;z-index:4}
nav{display:grid;gap:9px}nav a{color:var(--ink);font-size:16px;text-decoration:none}
nav a small{color:var(--red);margin-right:13px;font-variant-numeric:tabular-nums}
h1,h2{font-family:var(--serif);font-weight:600;line-height:1.35}
h1{font-size:48px;margin:8px 0 18px;letter-spacing:.015em}h2{font-size:26px;margin:0}
h3{font:600 19px/1.45 system-ui,sans-serif;margin:7px 0;overflow-wrap:anywhere}
p{margin:0 0 1em}a{color:var(--red);text-decoration-thickness:1px;text-underline-offset:4px}
a:hover,button:hover,summary:hover{text-decoration:underline}
.meta,small,.labels,.links,.eyebrow,.description{color:var(--muted);font-size:14px}
.eyebrow{letter-spacing:.08em}.labels,.links,.bar,.tools{display:flex;align-items:center;
flex-wrap:wrap;gap:6px 20px}.labels{justify-content:space-between}.labels b{font-weight:500}
.links{align-items:baseline;font-size:15px}.meta{margin:4px 0 10px;overflow-wrap:anywhere}
aside p{font-size:14px;color:var(--muted)}aside .description{margin-top:30px;
border-top:1px solid var(--line);padding-top:18px}
button,input,select{font:inherit;color:inherit;background:var(--bg);min-width:0}
button,summary,select{cursor:pointer}button{border:0;padding:0;color:var(--red);font-size:15px}
input,select{width:100%;outline-offset:3px;border:1px solid var(--line);border-radius:5px;
padding:8px 10px;min-height:43px;font-size:16px}
:focus-visible{outline:2px solid var(--red);outline-offset:4px}
#menu{position:fixed;top:14px;left:18px;z-index:5;padding:4px 9px;color:var(--ink);
border:1px solid var(--line);border-radius:5px}
body.narrow aside{display:none}body.narrow main{margin-left:0}
.filters{display:grid;grid-template-columns:1.35fr 1.05fr 1.25fr;gap:12px;margin:12px 0}
label{font-size:14px;color:var(--muted);display:block}label input,label select{
color:var(--ink);margin-top:4px}
.bar{justify-content:space-between;margin:16px 0 0}
section{margin-top:36px}summary{list-style:none}
summary::-webkit-details-marker{display:none}summary::before{content:"＋";color:var(--muted);
margin-right:6px}details[open]>summary::before{content:"−"}
section>details>summary{display:flex;align-items:center;margin-bottom:16px}
section>details>summary::before{order:2;margin-left:auto}
article{border-top:1px solid var(--line);padding:23px 0 25px}
.supp[open]{width:100%}.supp summary{color:var(--red)}.supp ul{padding-left:20px;
margin:4px 0;overflow-wrap:anywhere}.supp li{padding:4px 0}
#sources p{overflow-wrap:anywhere}#empty{padding:20px 0 0}
#results{margin-top:27px}.tools{justify-content:space-between;margin-bottom:14px}
[hidden]{display:none!important}
@media(max-width:930px){main{margin:0;padding:66px 24px 55px}aside{width:min(260px,92vw)}}
@media(max-width:600px){body{font-size:16px}h1{font-size:32px}h2{font-size:22px}
h3{font-size:17px}main{padding:65px 18px 40px}.filters{grid-template-columns:1fr 1fr;gap:8px}
.filters label:first-child{grid-column:1/-1}select{padding:8px 4px}.links{gap:7px 14px}}
</style></head>
<body>
<button id="menu" aria-controls="toc" aria-expanded="true">收起目录</button>
<aside id="toc">
<p>资料截至 @@DATE@@</p>
<nav aria-label="页内目录"><a href="#overview"><small>01</small>收录范围</a>
<a href="#search"><small>02</small>检索与筛选</a>
<a href="#results"><small>03</small>论文与补充材料</a>
<a href="#sources"><small>04</small>来源与使用说明</a></nav>
<p class="description">本地离线检索<br>阅读在线原文需要联网。<br>保留组只展示题录。</p>
<button id="collapse">折叠全部章节</button>
</aside>
<main><div class="wrap">
<header id="overview"><div class="eyebrow">蛋白质工程研究　/　文献与补充材料</div>
<h1>蛋白质物性研究论文库</h1>
<p>@@SUMMARY@@</p>
<p class="description">核查状态仅表示指定读数已核对。是否适合训练，仍需逐项审查材料、方法与条件。
<a href="#sources">查看统计口径</a></p></header>
<section id="search"><details open><summary><h2>检索与筛选</h2></summary>
<label for="query">可输入中文关键词、英文标题、DOI、PMID 或 PMCID</label>
<input id="query" type="search" autocomplete="off" placeholder="输入氧化、高压或英文词组">
<div class="filters">
<label>研究主题<select id="topic"><option value="">全部主题</option>@@TOPICS@@</select></label>
<label>补充文件<select id="files"><option value="">全部</option>
<option value="1">已收录</option><option value="0">未收录</option></select></label>
<label>核查状态<select id="review"><option value="">全部状态</option>
<option value="quant">定量已核查</option>@@STATES@@</select></label>
</div>
<div class="bar"><output id="count" aria-live="polite"></output>
<button id="clear">清空筛选</button></div>
</details></section>
<section id="results"><details open><summary><h2>论文与补充材料</h2></summary>
<div class="tools"><span class="description">优先显示已核查论文</span>
<button id="supplements">展开所列补充材料</button></div>
<p id="empty" hidden>没有符合条件的论文。请减少关键词或清空筛选。</p>
@@ITEMS@@
</details></section>
<section id="sources"><details open><summary><h2>来源与使用说明</h2></summary>
<p>@@PROVENANCE@@</p>
<p>中文检索采用研究主题和部分英文题名的中文别称。空格分开的词需同时匹配。
题名和 DOI 可按片段检索。定量核查区分化学与功能、物性实测和分子动力学模拟，三类分别统计。</p>
<p>本页只展示文献和文件目录。原件保存在本机项目内，使用及转发前请核对各论文的许可条件。</p>
<p>@@LINKS@@</p>
<a href="#overview">返回页首 ↑</a>
</details></section>
</div></main>
<script>
const one=id=>document.getElementById(id);
const query=one('query'), topic=one('topic'), files=one('files'), review=one('review');
const sections=Array.from(document.querySelectorAll('section>details'));
const docs=Array.from(document.querySelectorAll('article'));
const normalize=s=>s.normalize('NFKC').toLowerCase().replace(/\\s+/g,' ').trim();
const texts=docs.map(a=>normalize(a.querySelector('h3').textContent+' '+
 a.querySelector('.labels').textContent+' '+a.querySelector('.meta').textContent+' '+
 a.dataset.extra));
const mobile=matchMedia('(max-width:930px)');
function side(isOpen){
 document.body.classList.toggle('narrow',!isOpen);
 one('menu').textContent=isOpen?'收起目录':'打开目录';
 one('menu').setAttribute('aria-expanded',String(isOpen));
}
side(!mobile.matches);
mobile.addEventListener('change',()=>side(!mobile.matches));
one('menu').onclick=()=>side(document.body.classList.contains('narrow'));
document.addEventListener('keydown',ev=>{if(ev.key==='Escape')side(false)});
document.querySelectorAll('a[href^="#"]').forEach(a=>a.onclick=()=>{
 const target=one(a.hash.slice(1));
 const section=target.querySelector('details'); if(section)section.open=true;
 if(mobile.matches)side(false);
});
function sectionLabel(){
 one('collapse').textContent=sections.some(d=>d.open)?'折叠全部章节':'展开全部章节';
}
sections.forEach(d=>d.addEventListener('toggle',sectionLabel));
one('collapse').onclick=()=>{
 const value=!sections.some(d=>d.open); sections.forEach(d=>d.open=value);
 if(mobile.matches)side(false);
};
function visibleFiles(){return Array.from(document.querySelectorAll('article:not([hidden]) .supp'))}
function fileLabel(){
 const items=visibleFiles();
 one('supplements').hidden=!items.length;
 one('supplements').textContent=items.every(d=>d.open)?'收起所列补充材料':'展开所列补充材料';
}
document.querySelectorAll('.supp').forEach(d=>d.addEventListener('toggle',fileLabel));
one('supplements').onclick=()=>{
 const items=visibleFiles(), value=!items.every(d=>d.open);
 items.forEach(d=>d.open=value); fileLabel();
};
function filter(){
 const terms=normalize(query.value).replace(/^https?:\\/\\/(?:dx\\.)?doi\\.org\\//,'').split(' ');
 let n=0;
 docs.forEach((a,i)=>{
  const s=a.dataset;
  const match=(!topic.value||s.topic===topic.value)&&(!files.value||s.supp===files.value)
    &&(!review.value||s.status===review.value||
      (review.value==='quant'&&['paired','md_series','physics'].includes(s.status)))
    &&terms.every(t=>texts[i].includes(t));
  a.hidden=!match;if(match)n++;
 });
 one('count').textContent='符合条件 '+n+' 篇，共 '+docs.length+' 篇';
 one('empty').hidden=!!n; fileLabel();
}
function changed(){sections[1].open=true;filter()}
query.addEventListener('input',changed);
[topic,files,review].forEach(el=>el.addEventListener('change',changed));
one('clear').onclick=()=>{[query,topic,files,review].forEach(el=>el.value='');changed();query.focus()};
filter();
</script></body></html>
"""


def build(through="20261218"):
    """Add dated incremental batches explicitly. Do not change intake manifests."""
    if not re.fullmatch(r"[0-9]{8}", through):
        raise ValueError("Expected YYYYMMDD")
    date = datetime.strptime(through, "%Y%m%d")
    batches = {"20261218": SOURCE}
    for path in sorted(SOURCE.iterdir()):
        if (
            path.is_dir()
            and re.fullmatch(r"[0-9]{8}", path.name)
            and "20261218" < path.name <= through
        ):
            datetime.strptime(path.name, "%Y%m%d")
            batches[path.name] = path
    if through not in batches:
        raise ValueError("No complete manifest for the requested date")
    papers = []
    docs = defaultdict(list)
    added = []
    for stamp, folder in batches.items():
        part = rows(folder / "papers.csv")
        files = rows(folder / "documents.csv")
        ids = {r["pmcid"] for r in part}
        if ids != {r["pmcid"] for r in files} or not ids:
            raise ValueError("Paper and document inventories differ")
        if folder == SOURCE and len(part) != 171:
            raise ValueError("Unexpected 2026-12-18 manifest")
        if folder != SOURCE:
            added.extend(
                [
                    (folder / "papers.csv", stamp + " 论文题录"),
                    (folder / "documents.csv", stamp + " 文件清单"),
                ]
            )
        physics = folder / "physics.csv"
        confirmed = set()
        if physics.is_file():
            confirmed = {r["pmcid"] for r in rows(physics)}
            if not confirmed <= ids:
                raise ValueError("Unmatched physics source")
            added.append((physics, stamp + " 物性实测核查"))
        for r in part:
            if not re.fullmatch(r"PMC[0-9]+", r["pmcid"]):
                raise ValueError("Invalid PMC identifier")
            if r["pmcid"] in confirmed:
                if r["partition"] != "open" or r["review_status"] not in ("indexed", "physics"):
                    raise ValueError("Check overlapping or reserved review statuses")
                r["review_status"] = "physics"
            papers.append(dict(r, batch=stamp))
        for row in files:
            docs[row["pmcid"]].append(row)
    for key in ("pmcid", "pmid", "doi", "title"):
        clean = {re.sub(r"\s+", " ", r[key]).strip().casefold() for r in papers}
        if not all(clean) or len(clean) != len(papers):
            raise ValueError("Duplicate or missing " + key)
    statuses = Counter(r["review_status"] for r in papers)
    topics = Counter((r["topic"], r["topic_zh"]) for r in papers)
    by_rank = sorted(
        papers,
        key=lambda r: (list(STATE).index(r["review_status"]), r["topic"], r["title"].lower()),
    )
    with_supp = sum(bool(int(r["n_supplements"])) for r in papers)
    supplements = sum(int(r["n_supplements"]) for r in papers)
    reserved = sum(int(r["n_supplements"]) for r in papers if r["partition"] == "reserved")
    refs = [
        (HERE / "README.md", "本轮研究报告"),
        (SOURCE / "README.md", "维护与更新手册"),
        (SOURCE / "physics.csv", "乳清蛋白物性实测"),
        (SOURCE / "papers.csv", "论文题录"),
        (SOURCE / "documents.csv", "文件清单"),
        (SOURCE / "queries.csv", "检索式"),
        (SOURCE / "table_index.csv", "原文表格索引"),
        (SOURCE.parent / "v6_chemistry/README.md", "化学与功能核查说明"),
        (SOURCE / "md_check.csv", "模拟读数核查"),
        (HERE / "library.py", "页面生成脚本"),
    ]
    refs.extend(added)
    values = {
        "DATE": date.strftime("%Y.%m.%d"),
        "SUMMARY": (
            f"收录 {len(papers)} 篇论文，其中 {with_supp} 篇附有补充文件。"
            f"已核查 {statuses['paired']} 篇的化学与功能记录、"
            f"{statuses['physics']} 篇的物性实测和 {statuses['md_series']} 篇的模拟读数。"
            f"另有 {statuses['reserved']} 篇作为外部验证候选，暂不开放原件。"
        ),
        "PROVENANCE": (
            f"截至 {date:%Y 年 %m 月 %d 日}，共归档 {len(papers)} 份 PMC 原文 XML "
            f"和 {supplements} 份补充文件，按文献和文件计数。"
            f"保留组的 {statuses['reserved']} 份原文及 {reserved} 份补充文件计入总数，"
            "页面不提供这些文件的链接。"
        ),
        "TOPICS": "".join(
            f'<option value="{e(k)}">{e(v)}（{n}）</option>' for (k, v), n in topics.most_common()
        ),
        "STATES": "".join(f'<option value="{k}">{v}</option>' for k, v in STATE.items()),
        "LINKS": " · ".join(
            f'<a href="{link(path)}">{label}（{path.name}）</a>' for path, label in refs
        ),
        "ITEMS": "".join(item(r, docs[r["pmcid"]]) for r in by_rank),
    }
    return re.sub(r"@@([A-Z]+)@@", lambda m: values[m[1]], PAGE)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--through", default="20261218", metavar="YYYYMMDD")
    args = parser.parse_args()
    (HERE / "library.html").write_text(build(args.through), encoding="utf-8")
