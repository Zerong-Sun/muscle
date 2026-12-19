"""Offline Chinese study reader. Only aggregate values are embedded."""

# ruff: noqa: E501
import json
import re
from pathlib import Path

from markdown_it import MarkdownIt
from render_dry_budget import render as render_budget

ROOT = Path(__file__).resolve().parents[2]
DEST = ROOT / "outputs/alkaliprotein/dry-program-2026-12-13"
PAPER = ROOT / "prd/alkali/dry_study_2026-12-14.md"
PLAN = ROOT / "prd/alkali/dry_program_protocol_2026-12-13.md"
NAMES = {
    "conditions": "工况",
    "conditions_rbf": "工况 RBF",
    "conditions_sequence": "工况 + 理化",
    "conditions_sequence_rbf": "工况 + 理化 RBF",
    "sequence_only": "仅序列理化",
    "constant": "历史常数",
    "esm35m": "ESM-2 35M",
    "esm150m": "ESM-2 150M",
    "esm35m_rbf": "ESM-2 35M RBF",
    "esm150m_rbf": "ESM-2 150M RBF",
    "esm1v": "ESM-1v",
    "esm1v_phopt": "ESM-1v + pH",
    "rlattr": "EpHod RLATtr",
}

SHELL = """<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'">
<title>碱敏评分的证据边界 · AlkaliProtein</title>
<style>
:root{--ink:#142f37;--paper:#f5f6f1;--soft:#566d70;--rule:#d6e1dc;--green:#006c63;--accent:#a1492d}
*{box-sizing:border-box}html{scroll-padding-top:18px}
body{margin:0;color:var(--ink);background:var(--paper);font:16px/1.85 system-ui,"PingFang SC","Microsoft Yahei",sans-serif;font-variant-numeric:tabular-nums}
a{color:var(--green);text-underline-offset:4px}a:hover{color:var(--accent)}
main,.mast{max-width:1170px;margin:auto;width:92%}
.mast{padding:19px 0;border-bottom:1px solid var(--rule);display:flex;align-items:center;justify-content:space-between;gap:20px}
.brand,b,strong{font-weight:680}.brand{letter-spacing:.05em}.mast span{color:var(--soft);font-size:13px}
.links{display:flex;flex-wrap:wrap;gap:8px 23px;font-size:14px}
header{padding:42px 0 30px}small,.meta,.label{font-size:13px;color:var(--soft)}.label{color:var(--green);letter-spacing:.08em;font-weight:650}
h1,h2,h3,p{margin:0}h1{font-size:clamp(30px,4.05vw,50px);line-height:1.24;letter-spacing:-.032em;margin:10px 0 16px}header p{max-width:930px;color:#38545a;font-size:17px}
.cards{display:grid;grid-template-columns:repeat(4,1fr);background:#123e40;color:white;border-radius:13px;overflow:hidden}
.cards>div{padding:20px 24px}.cards>div+div{border-left:1px solid #416362}
.cards b{display:block;font-size:35px;line-height:1.18;margin:5px 0 8px;color:#c2efdb}
.cards span{font-size:14px}.cards small{color:#c5d9d6;display:block}
.compare{margin:24px 0 36px;display:grid;grid-template-columns:1.5fr 1fr;gap:20px}
.panel{background:#fff;border:1px solid var(--rule);border-radius:13px;padding:23px 26px;min-width:0}
.panel h2{font-size:21px;line-height:1.4}.panel p{font-size:14px;line-height:1.65;color:var(--soft);margin:9px 0}
.switch{display:flex;flex-wrap:wrap;gap:6px;margin:15px 0 12px}
button{background:#eff3f0;color:var(--ink);font:inherit;font-size:13px;border-radius:6px;padding:5px 12px;cursor:pointer;border:1px solid transparent}
button[aria-pressed=true]{color:white;background:var(--green)}
button:focus-visible,a:focus-visible{outline:3px solid #cd714c;outline-offset:3px}
.bar{display:grid;grid-template-columns:136px 1fr 48px;align-items:center;gap:10px;font-size:13px;margin:5px 0}
.track{display:block;background:#edf2f0;height:11px;position:relative}
.track i{height:100%;background:#82a8a4;display:block}.bar:first-child i{background:var(--green)}
.track:after{content:"";position:absolute;border-left:2px dotted var(--accent);top:-3px;bottom:-3px;left:var(--mark)}
.bar b{text-align:right}.bar:first-child b{color:var(--green)}
#leader{color:var(--green);font-size:14px;font-weight:650}
.note{padding:15px 0;border-top:1px solid var(--rule);margin-top:13px}
.note:last-child{padding-bottom:0}.note b{font-size:16px}.note p{margin:4px 0 6px}.note a{font-size:14px}
.study{display:grid;grid-template-columns:220px minmax(0,1fr);gap:36px;border-top:1px solid var(--rule);padding:28px 0 66px}
aside{position:sticky;align-self:start;top:16px;max-height:96vh;overflow:auto}
aside a{display:block;text-decoration:none;font-size:14px;padding:5px 0}
aside .links{border-top:1px solid var(--rule);margin:18px 0;padding-top:12px;display:block}
article{max-width:865px;min-width:0;overflow-wrap:anywhere}article h2{font-size:25px;border-top:1px solid var(--rule);padding:32px 0 4px;margin-top:38px;line-height:1.4}
article h2:first-child{margin:0;padding:0;border:none}article p,article ul{margin:14px 0}article li+li{margin-top:9px}
article h3{margin:28px 0 5px}article strong{color:#0a514e}
.scroll{max-width:100%;overflow:auto;margin:18px 0}
table{border-spacing:0;border-collapse:collapse;background:white;width:100%;font-size:14px;line-height:1.5}
th,td{padding:10px 12px;border-bottom:1px solid var(--rule);vertical-align:middle;min-width:66px}
th{background:#e0ece6;font-weight:630}th:first-child,td:first-child{min-width:148px;text-align:left}
tr:nth-child(even){background:#fbfcfa}
footer{padding:16px 0 32px;border-top:1px solid var(--rule)}
@media(max-width:930px){.compare,.study{grid-template-columns:minmax(0,1fr)}.study{gap:20px}aside{position:static;max-height:none}aside nav{display:grid;grid-template-columns:repeat(2,1fr)}aside .links{display:flex}.cards{grid-template-columns:1fr 1fr}.cards>div:nth-child(3){border:0}.cards>div{padding:15px 18px}}
@media(max-width:570px){.label{font-size:11px;letter-spacing:.02em}h1{font-size:clamp(22px,6.35vw,29px)}body{font-size:15px}.mast{align-items:flex-start;flex-direction:column;gap:5px;padding:12px 0}.links{font-size:13px;gap:3px 14px}.mast span{font-size:11px}header{padding:25px 0 20px}header p{font-size:15px}.cards>div{padding:13px}.cards b{font-size:27px}.cards small{font-size:11px}.cards span{font-size:12px}.panel{padding:17px}.panel h2{font-size:19px}.bar{grid-template-columns:110px 1fr 38px;gap:6px;font-size:12px}.switch button{padding:4px 8px}article h2{font-size:21px}aside a{font-size:13px}article ul{padding-left:20px}}
@media print{body{font-size:11pt;background:white}.mast,aside,.switch,.links,footer{display:none}.study{display:block}.panel,.cards{break-inside:avoid;print-color-adjust:exact}.cards>div{padding:12px}.cards b{font-size:23px}.cards{grid-template-columns:repeat(4,1fr)}.compare{display:block}.panel{margin-bottom:8px}article h2,article h3{break-after:avoid}article{max-width:none}tr{break-inside:avoid}.scroll{overflow:visible}th,td,th:first-child,td:first-child{min-width:0;font-size:9pt;padding:5px}thead{display:table-header-group}}
</style></head>
<body id="top">
<div class="mast"><div class="brand">AlkaliProtein　<span>研究档案　/　2026.12.14</span></div>
<nav class="links"><a href="#abstract">研究稿</a><a href="budget.html">统计模拟 ↗</a><a href="benchmark.csv">指标表 ↓</a><a href="README.md">复核说明</a></nav></div>
<main><header><div class="label">碱敏评分　 /　 10 个方向　 ·　 8 个阶段　 ·　 回顾性研究</div>
<h1>能排对顺序，能估准差距吗？</h1>
<p>在相同工况下，理化分支能排对多数样品对，却明显低估了差距。四个化学分项也没有在两组配基上表现出一致的加权优势。现阶段保留分项提示，并把排序和功能误差分开报告。</p></header>
<section class="cards" aria-label="历史留出结果">
<div><span>同工况方向判对</span><b>44 / 51</b><small>工况加理化 · 3 个组</small></div>
<div><span>同工况差值命中</span><b>0 / 51</b><small>13 个匹配分支均如此</small></div>
<div><span>最佳历史模型误差</span><b>28.20</b><small>酶残活 · 研究等权 · 百分点</small></div>
<div><span>固定加权误差下界</span><b>27.25</b><small>34 列 · 已知答案 · 目标 20</small></div>
</section>
<section class="compare"><div class="panel">
<h2>改变统计口径，领先者会变</h2>
<p>酶残活 · 联合严格留出 62 条 · 13 个匹配分支。区间 MAE 越小越好，横轴 0–55 个百分点。</p>
<div class="switch" role="group" aria-label="权重口径">
<button aria-pressed="true" data-k="study">研究等权</button><button aria-pressed="false" data-k="group">组等权</button><button aria-pressed="false" data-k="pooled">逐行等权</button></div>
<div id="chart"></div><div id="leader" aria-live="polite"></div>
<small id="meaning"></small></div>
<div class="panel"><h2>三个复核重点</h2>
<div class="note"><b>四项加权是否稳定</b><p>沿用历史名义 pH 时，等权在 CH1 配基和三螺旋配基上分别为 43.22% 和 76.22%。原始记录无法支持完整四项打分。</p><a href="#s2">查看减项与并列分析 →</a></div>
<div class="note"><b>来源差异能解释多少</b><p>仅使用字段缺失模式的探索性对照，研究等权误差为 23.31 点。每项研究仅出现一种模式，尚不能分离来源和分子效应。</p><a href="#s4">核对结构与来源 →</a></div>
<div class="note"><b>小样本能检出什么</b><p>在中等信号假设下，6 个对象各重复 2 次的检出率为 14.71%。切换情景可以看到偏移、波动和多重比较的影响。</p><a href="budget.html">探索 126 组模拟 →</a></div>
</div></section>
<section class="study"><aside><div class="label">阅读全文</div><nav>__TOC__</nav>
<div class="links"><a href="protocol.md">分析方案</a><a href="study.md">中文研究稿</a><a href="stages.csv">阶段验收表</a><a href="sensitivity.csv">阈值扫描</a><a href="benchmark.duckdb">结果库 · DuckDB</a><a href="evidence.sqlite">证据索引 · SQLite</a><a href="verification.json">校验记录</a><a href="#top">回到顶部 ↑</a></div></aside>
<article>__STUDY__</article></section><footer class="meta">仅用于回顾性复核　 ·　 数据以冻结档案为准　 ·　 <a href="#top">返回顶部 ↑</a></footer></main>
<script>
const models=__DATA__;
function paint(key){
 let col=key+'_interval_mae',rows=models.slice().sort((a,b)=>a[col]-b[col]);
 let chart=document.querySelector('#chart');chart.replaceChildren();
 chart.style.setProperty('--mark',key==='study'?(20/55*100)+'%':'-30px');
 for (const row of rows) {
  const line=document.createElement('div');line.className='bar';
  line.innerHTML='<span></span><div class="track"><i></i></div><b></b>';
  line.firstChild.textContent=row.name;line.lastChild.textContent=row[col].toFixed(2);
  const track=line.querySelector('.track');track.style.setProperty('--mark',key==='study'?(20/55*100)+'%':'-9999px');
  line.querySelector('i').style.width=(100*row[col]/55)+'%';chart.append(line);
 }
 document.querySelector('#leader').textContent='本口径最低　'+rows[0].name+'　'+rows[0][col].toFixed(2)+' 点';
 document.querySelector('#meaning').textContent=({study:'7 项研究分别等权。虚线为本口径的 20 点项目目标。',group:'5 个隔离组分别等权。每组内部按观测行求均值。',pooled:'所有观测行等权。观测条数较多的研究会占更大比重。'})[key];
 for(const b of document.querySelectorAll('button'))b.setAttribute('aria-pressed',String(b.dataset.k===key));
}
for (const b of document.querySelectorAll('button')) b.addEventListener('click',()=>paint(b.dataset.k));
paint('study');
</script></body></html>"""


def render(folder=DEST):
    paper = PAPER.read_text()
    study = MarkdownIt("commonmark").enable("table").render(paper[paper.index("## 摘要") :])
    study = study.replace("<table>", '<div class="scroll" tabindex="0"><table>').replace(
        "</table>", "</table></div>"
    )
    titles = [
        "摘要",
        "研究设计",
        "01　配对回放",
        "02　四项化学分",
        "03　证据与时间",
        "04　结构与工况",
        "05　模型基准",
        "06　误差下界",
        "07　统计预算",
        "08　复核与讨论",
    ]
    ids = ["abstract", "design", *[f"s{i}" for i in range(1, 9)]]
    if len(re.findall(r"<h2>", study)) != len(ids):
        raise ValueError("Missing study sections")
    toc = ""
    for key, title in zip(ids, titles, strict=True):
        study = study.replace("<h2>", f'<h2 id="{key}">', 1)
        toc += f'<a href="#{key}">{title}</a>'
    methods = json.loads((folder / "benchmark.json").read_text())["methods"]
    if set(methods) != set(NAMES):
        raise ValueError("Comparison changed")
    data = json.dumps(
        [v | {"name": NAMES[k]} for k, v in methods.items()], ensure_ascii=False, allow_nan=False
    )
    report = SHELL.replace("__TOC__", toc).replace("__DATA__", data).replace("__STUDY__", study)
    (folder / "study.md").write_text(paper)
    (folder / "protocol.md").write_bytes(PLAN.read_bytes())
    (folder / "report.html").write_text(report)
    render_budget(folder)
    return folder / "report.html"


if __name__ == "__main__":
    print(render())
