"""Build the self-contained Chinese ranking simulation appendix from simulation.json."""

# The offline HTML, CSS and JS template retains its own formatting.
# ruff: noqa: E501

import argparse
import json
import math
from itertools import product
from pathlib import Path

DEFAULT = Path(__file__).resolve().parents[2] / "outputs/alkaliprotein/dry-program-2026-12-13"
SCENARIOS = {"moderate", "weak", "strong", "low_noise", "rounded", "batch"}
SIZES = (4, 5, 6, 8, 12, 16, 24)
REPEATS = (1, 2, 4)


def _check(data):
    """Guard the fixed simulation schema and accounting before embedding the document."""
    if (
        set(data["scenarios"]) != SCENARIOS
        or data["trials_per_cell"] != 10000
        or data["parameters"]
        != ["latent_correlation", "random_sd", "persistent_group_shift", "rounding_unit"]
        or [r["n"] for r in data["null"]] != list(SIZES)
        or [r["n"] for r in data["shared_nuisance"]] != [12, 16, 24]
    ):
        raise ValueError("Unexpected simulation layout")
    expected = set(product(SCENARIOS, SIZES, REPEATS))
    for row in data["grid"]:
        key = row["scenario"], row["n"], row["repeats"]
        if key not in expected or row["readings"] != 2 * row["n"] * row["repeats"]:
            raise ValueError("Invalid or repeated simulation cell")
        expected.remove(key)
        outcomes = [row[k + "_than_comparator"] for k in ("better", "worse")]
        outcomes.append(row["equal_to_comparator"])
        p = row["detection"]
        if (
            not math.isclose(sum(outcomes), 1)
            or not all(
                0 <= row[k] <= 1
                for k in (
                    "detection",
                    "mean_concordance",
                    "tie_share",
                    "no_contrast",
                    "reversed_direction",
                )
            )
            or not all(0 <= v <= 1 for v in outcomes)
            or not math.isclose(row["mc_se"] ** 2, p * (1 - p) / data["trials_per_cell"])
        ):
            raise ValueError("Inconsistent simulation probabilities")
    if expected:
        raise ValueError("Incomplete simulation grid")
    for row in data["null"]:
        if (
            not math.isclose(1 - (1 - row["exact_single"]) ** 5, row["exact_any_five"])
            or not 0 <= row["exact_bonferroni"] <= 0.05
            or not 0 <= row["exact_single"] <= 0.05
            or not all(0 <= row[k] <= 1 for k in ("single", "any_five", "bonferroni"))
        ):
            raise ValueError("Unexpected false positive rates")
    for row in data["shared_nuisance"]:
        if row["groups"] != 4 or not all(
            0 <= row[k] <= 1
            for k in ("pooled_rejection", "within_group_rejection", "exact_within_group")
        ):
            raise ValueError("Unexpected grouped simulation")


def render(folder: Path) -> Path:
    data = json.loads((folder / "simulation.json").read_text(encoding="utf-8"))
    _check(data)
    safe = json.dumps(data, allow_nan=False, separators=(",", ":")).replace("<", r"\u003c")
    path = folder / "budget.html"
    path.write_text(PAGE.replace("__SIMULATION__", safe), encoding="utf-8")
    return path


PAGE = r"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'">
<title>排序信号与统计误报 · AlkaliProtein</title>
<style>
:root{--ink:#122f36;--muted:#53686b;--faint:#dee6e4;--teal:#006f68;--rust:#ad492a;--paper:#f4f6f3}
*{box-sizing:border-box}
body{margin:0;background:var(--paper);color:var(--ink);font:15px/1.65 system-ui,"PingFang SC","Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}
main,nav,footer{max-width:1220px;margin:auto;width:92%}
nav,footer,.row{display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:12px}
nav{padding:20px 0;border-bottom:1px solid #cfd9d5}
.brand{font-size:16px;font-weight:750;letter-spacing:.4px}
.brand span{border-left:1px solid #b9c8c4;margin-left:14px;padding-left:14px;font-size:13px;font-weight:500}
a{color:var(--teal);font-weight:650;text-decoration:none}a:hover{text-decoration:underline}
header{padding:36px 0 28px}h1,h2,h3,p{margin:0}
h1{font:700 clamp(30px,4.2vw,51px)/1.35 "Songti SC","Noto Serif CJK SC",serif;letter-spacing:-.025em}
header p,.sub{color:var(--muted);margin-top:8px}
header p{font-size:16px}h2{font-size:20px;line-height:1.4}h3{font-size:16px}
.index{font:600 13px ui-monospace,monospace;color:var(--teal);margin-right:12px;vertical-align:3px}
.panel{background:white;border:1px solid var(--faint);border-radius:18px;padding:25px}
.sub,.note,footer{font-size:13px;color:var(--muted)}
button,select{font:inherit;font-size:14px;cursor:pointer;border:1px solid #c9d6d2;border-radius:8px;background:white;color:var(--ink);min-height:40px;padding:6px 11px}
button:hover,select:hover{background:#ecf5f2}button[aria-pressed=true]{color:white;background:var(--ink);border-color:var(--ink)}
button:focus-visible,select:focus-visible,a:focus-visible{outline:3px solid #e29337;outline-offset:3px}
label{font-size:13px;color:var(--muted);display:inline-flex;gap:7px;align-items:center}
.controls,.legend,.sizes{display:flex;align-items:center;gap:7px;flex-wrap:wrap}
.sizes{gap:5px}.sizes button{min-width:41px;padding:4px 8px}
.legend button{font-size:13px;padding:4px 9px;border-radius:20px;min-height:35px}
.legend b{color:var(--key);margin-right:6px}.legend button[aria-pressed=true]{color:var(--key);background:var(--wash);border-color:var(--key)}
.graph{display:grid;grid-template-columns:minmax(0,1fr) 305px;gap:28px;margin-top:22px}
#chart{width:100%;display:block;height:300px;overflow:visible;touch-action:pan-y}
#chart [data-pick]{cursor:pointer}
.plot{min-width:0}aside{padding:22px 23px;border-radius:14px;background:#113940;color:#fff}
aside .note,aside .sub{color:#c5dadc}aside .sub{margin-top:3px}
#value{font-size:46px;font-weight:650;line-height:1.35;color:#97e3d2;letter-spacing:-1px}
aside dl{display:grid;grid-template-columns:1fr auto;gap:5px 15px;font-size:13px;margin:15px 0;padding-top:13px;border-top:1px solid #45656b}
dt{color:#c5dadc}dd{text-align:right;margin:0;font-weight:650}
#breakdown{font-size:12px;display:flex;justify-content:space-between;gap:4px;flex-wrap:wrap}
#stack{display:flex;height:7px;overflow:hidden;border-radius:6px;margin:8px 0 6px}
#assumption{border-top:1px solid var(--faint);margin-top:15px;padding-top:12px}
.same{margin-top:22px;border-top:1px solid var(--faint);padding-top:18px}
.scroll{overflow:auto}table{width:100%;text-align:right;border-collapse:collapse;font-size:14px;margin-top:12px;white-space:nowrap}
td,th{padding:9px 12px;border-bottom:1px solid var(--faint)}th{color:var(--muted);font-weight:500;font-size:13px}
td:first-child,th:first-child{text-align:left}tr.selected{background:#e4f4ed;color:#075d57;font-weight:650}
.lower{display:grid;grid-template-columns:1fr 1fr;gap:16px;margin:16px 0}
.lower .controls{margin-top:14px}.lower .row{gap:8px}
.bars{display:grid;gap:14px;margin:22px 0 12px}
.bar{display:grid;grid-template-columns:101px 1fr 69px;align-items:center;gap:8px;font-size:14px}
.bar strong{text-align:right}.track{height:12px;background:#edf1f0;border-radius:3px;overflow:hidden}
.fill{display:block;height:100%;border-radius:3px}
details{margin:16px 0 24px;background:#edf1ee;padding:18px 23px;border-radius:14px}
summary{font-size:15px;cursor:pointer;font-weight:650}
details p{margin-top:10px;font-size:14px;color:#415c60}
footer{border-top:1px solid #cfd9d5;padding:17px 0 38px}
@media(max-width:930px){.graph{grid-template-columns:1fr}.lower{grid-template-columns:1fr}aside dl{grid-template-columns:1fr auto 1fr auto}#value{font-size:38px}}
@media(max-width:580px){.panel{padding:16px}.row{gap:10px}header{padding:24px 0 20px}header p{font-size:14px}.brand span{font-size:12px;margin-left:7px;padding-left:7px}.brand,nav a{font-size:14px}h2{font-size:18px}.controls{gap:7px;align-items:flex-start}label{flex-wrap:wrap;gap:4px}button,select{font-size:13px;padding:7px}#chart{height:240px}.graph{gap:16px;margin-top:17px}aside dl{grid-template-columns:1fr auto}.sizes{display:grid;grid-template-columns:repeat(7,1fr);width:100%}.sizes button{min-width:0}.legend{gap:4px}.legend button{padding:3px 7px}.bar{grid-template-columns:92px 1fr 59px;font-size:13px}.same td,.same th{padding:7px 8px}#assumption{font-size:12px}}
</style>
</head>
<body>
<nav><div class="brand">AlkaliProtein<span>统计模拟附页</span></div><a href="report.html">← 返回主报告</a></nav>
<main>
<header><h1>排序信号有多容易被检出？</h1>
<p>从匿名随机数据出发，观察信号强度、样本数和重复次数如何影响排序判断。每种组合模拟 10,000 轮。</p></header>
<noscript>本页依靠浏览器的 JavaScript 展示离线图表。</noscript>
<section class="panel">
<div class="row">
<h2><span class="index">01</span>样本数与排序表现</h2>
<div class="controls">
<label>情景<select id="scenario">
<option value="moderate">中等信号</option><option value="weak">弱信号</option>
<option value="strong">强信号</option><option value="low_noise">低噪声</option>
<option value="rounded">读数取整</option><option value="batch">持续偏移</option></select></label>
<label>指标<select id="metric">
<option value="detection">检出率</option><option value="mean_concordance">平均一致率</option>
<option value="better_than_comparator">胜过对照的比例</option><option value="reversed_direction">方向相反的比例</option>
</select></label>
</div></div>
<p class="sub" id="definition"></p>
<div class="graph">
<div class="plot">
<div class="row"><div id="legend" class="legend" role="group" aria-label="选择重复次数"></div><span class="note">点击折线上的点查看数值</span></div>
<svg id="chart" role="img" aria-label="排序表现折线图"></svg>
<div class="row"><span class="note">独立样本数 · 档位等距</span><div id="sizes" class="sizes" role="group" aria-label="选择独立样本数"></div></div>
<p class="note" id="assumption"></p>
</div>
<aside aria-live="polite">
<div class="row"><b id="metricName"></b><span id="pick" class="note"></span></div>
<div id="value"></div><div class="sub" id="budget"></div>
<dl id="facts"></dl>
<p class="note">每轮与较弱对照比较</p>
<div id="stack"></div><div id="breakdown"></div>
</aside>
</div>
<div class="same">
<div class="row"><h3 id="sameTitle"></h3><span class="note">抽象读数单位 = 2 × 独立样本数 × 重复次数</span></div>
<p class="sub">表中列出总量相同的全部已模拟组合。每个样本只生成一个带噪的观测值，系数 2 用于配对记账。实际费用和两次测量各自的误差未建模。</p>
<div class="scroll"><table><thead><tr><th>样本数 × 重复次数</th><th>检出率</th><th>平均一致率</th><th>胜过对照</th><th>方向相反</th></tr></thead><tbody id="same"></tbody></table></div>
</div>
</section>
<div class="lower">
<section class="panel">
<h2><span class="index">02</span>五次择优会增加误报</h2>
<p class="sub">没有真实关联时，尝试五个相互独立的随机排序，只要有一个显著就报告。单侧名义水平为 5%，Bonferroni 校正后每次为 1%。</p>
<div class="controls">
<label>样本数<select id="nullN"></select></label>
<label>显示<select id="mode"><option value="exact_">精确概率</option><option value="">模拟频率</option></select></label>
</div>
<div class="bars" id="falseAlarm" aria-live="polite"></div>
<p class="note" id="nullNote"></p>
</section>
<section class="panel">
<h2><span class="index">03</span>共同偏移能制造表面关联</h2>
<p class="sub">样本分为四个等大的组。评分和观测共享同一组别偏移，组内没有关联。合并检验会把组间差异计入信号。</p>
<div class="controls"><label>样本数<select id="blockN"></select></label></div>
<div class="bars" id="nuisance" aria-live="polite"></div>
<p class="note">条长以 100% 为满格。组内检验只累计同组样本之间的逆序数。合并检验衡量总体关联，拒绝率无法直接解释为组内误报率。</p>
</section>
</div>
<details><summary>模拟的假设和证据边界</summary>
<p><b>排序检验</b>　潜在真值来自独立标准正态抽样。评分连续，预先指定正关联方向，按观测中的并列情况计算逆序数的单侧精确检验。零假设要求可交换性，样本对之间共享样本。</p>
<p><b>重复与偏移</b>　独立随机噪声的标准差按重复次数的平方根缩小。持续偏移情景给每个样本独立分配正负偏移，重复时保持不变。读数取整情景将平均后的观测按 0.5 取整。第三节单独考察共享偏移。</p>
<p><b>并列与分母</b>　一致率按轮计算，去掉观测并列的样本对，再对有可比对的轮次等权平均。其他比例使用全部轮次。整轮没有可比对时，计为未检出、方向未反转、与对照打平。</p>
<p><b>模型比较</b>　对照评分与真值的相关系数低 0.15。胜负依据同一轮中的逆序数，胜率本身没有做显著性检验。第二节的五项独立假设只用于无关联的模拟。</p>
<p><b>解释范围</b>　蒙特卡洛标准误只度量模拟频率的抽样波动。结果依赖设定的信号、噪声和分组，无法推断真实场景的检出率或所需样本数。</p>
</details>
</main>
<footer><span id="source"></span><a href="report.html">返回主报告 ↑</a></footer>
<script id="data" type="application/json">__SIMULATION__</script>
<script>
'use strict';
const get=id=>document.getElementById(id);
const d=JSON.parse(get('data').textContent), sizes=d.null.map(row=>row.n);
const pct=x=>(x*100).toFixed(2)+'%', selected=id=>get(id).selectedOptions[0].text;
const colors=['#006f68','#3159ab','#ac4927'],washes=['#e5f4ef','#eaf0fe','#faeee8'];
const styles=['','8 4','2 4'], markers=['●','■','◆'], repeats=[1,2,4];
const definitions={
 detection:'检出率表示预先指定的单侧排序检验在 5% 水平下达到显著的轮次比例。',
 mean_concordance:'平均一致率表示一轮中方向一致的可比样本对所占比例，再对有效轮次取平均。',
 better_than_comparator:'同一轮中，两项评分面对相同观测。图中显示主评分比对照出现更少逆序的轮次比例。',
 reversed_direction:'当一轮中过半可比样本对的方向与预期相反，就记为一次方向相反。'
};
let n=12,r=2;
function grid(){return d.grid.filter(t=>t.scenario===get('scenario').value)}
function controls(){
 get('legend').innerHTML=repeats.map((a,k)=>`<button type="button" data-r="${a}" style="--key:${colors[k]};--wash:${washes[k]}"><b>${markers[k]}</b>重复 ${a} 次</button>`).join('');
 get('sizes').innerHTML=sizes.map(v=>`<button type="button" data-n="${v}">${v}</button>`).join('');
 for(const el of document.querySelectorAll('[data-r]'))el.onclick=()=>{r=Number(el.dataset.r);update()};
 for(const el of document.querySelectorAll('[data-n]'))el.onclick=()=>{n=Number(el.dataset.n);update()};
 for(const [key,rows] of [['nullN',d.null],['blockN',d.shared_nuisance]]){
   get(key).innerHTML=rows.map(a=>`<option value="${a.n}">${a.n}</option>`).join('');
   get(key).value='24';
 }
 get('metric').onchange=get('scenario').onchange=update;
 get('mode').onchange=get('nullN').onchange=falseAlarm;
 get('blockN').onchange=nuisance;
 get('source').textContent=`离线模拟 · ${d.grid.length} 种组合 · 随机种子 ${d.seed}`;
}
function chart(){
 const canvas=get('chart'), metric=get('metric').value;
 const W=canvas.clientWidth,H=canvas.clientHeight;
 if(!W||!H)return;
 const top=24,bottom=H-32,dx=(W-70)/(sizes.length-1);
 const cx=a=>43+sizes.indexOf(a)*dx, cy=b=>bottom-b*(bottom-top);
 canvas.setAttribute('viewBox',`0 0 ${W} ${H}`);
 canvas.setAttribute('aria-label',selected('scenario')+' · '+selected('metric')+' · 按样本数及重复次数分组');
 let p=`<rect x="${cx(n)-Math.min(dx*.39,21)}" y="${top-10}" width="${Math.min(dx*.78,42)}" height="${bottom-top+18}" rx="8" fill="#edf3f2"/>`;
 for(const tick of [0,.25,.5,.75,1]){
   p+=`<line x1="37" x2="${W-16}" y1="${cy(tick)}" y2="${cy(tick)}" stroke="#dce5e4" stroke-dasharray="3 3"/>
   <text x="29" y="${cy(tick)+4}" font-size="11" fill="#53686b" text-anchor="end">${tick*100}%</text>`;
 }
 sizes.forEach(a=>p+=`<text x="${cx(a)}" y="${H-7}" text-anchor="middle" font-size="12" font-weight="${a===n?750:400}" fill="#29494f">${a}</text>`);
 const rows=grid();
 for(const v of [...repeats.filter(a=>a!==r),r]){
   const k=repeats.indexOf(v), color=colors[k];
   const points=sizes.map(a=>rows.find(t=>t.n===a&&t.repeats===v));
   p+=`<polyline fill="none" stroke="${color}" opacity="${v===r?1:.65}" stroke-width="${v===r?3.3:2}" stroke-linejoin="round" stroke-linecap="round" stroke-dasharray="${styles[k]||'none'}" points="${points.map(t=>cx(t.n)+','+cy(t[metric])).join(' ')}"/>`;
   for(const a of points){
     const x=cx(a.n),y=cy(a[metric]),active=v===r&&a.n===n;
     const marker=k===0?'<circle r="4"/>':k===1?'<rect x="-3.6" y="-3.6" width="7.2" height="7.2"/>':'<path d="M0,-5 L5,0 0,5 -5,0 Z"/>';
     p+=`<g transform="translate(${x},${y})" data-pick="${a.n}" data-times="${v}">
     <title>${a.n} 个样本 · 重复 ${v} 次 · ${pct(a[metric])}</title>
     ${active?'<circle r="8.7" fill="white" stroke="'+color+'" stroke-width="2"/>':''}
     <g fill="${v===r?color:'white'}" stroke="${color}" stroke-width="1.75">${marker}</g><circle r="9" fill="transparent"/></g>`;
   }
 }
 canvas.innerHTML=p;
 canvas.onclick=e=>{
   const g=e.target.closest('[data-pick]');
   if(g){n=Number(g.dataset.pick);r=Number(g.dataset.times);update()}
 };
}
function update(){
 const metric=get('metric').value,rows=grid(),t=rows.find(a=>a.n===n&&a.repeats===r);
 for(const b of document.querySelectorAll('[data-n]'))b.setAttribute('aria-pressed',+b.dataset.n===n);
 for(const b of document.querySelectorAll('[data-r]'))b.setAttribute('aria-pressed',+b.dataset.r===r);
 get('metricName').textContent=selected('metric');
 get('definition').textContent=definitions[metric];
 get('value').textContent=pct(t[metric]);
 get('pick').textContent=n+' 个样本 × '+r+' 次';
 get('budget').textContent='共 '+t.readings+' 个抽象读数单位';
 const facts=[['检出率标准误',(t.mc_se*100).toFixed(2)+' 个百分点'],['平均一致率',pct(t.mean_concordance)],['样本对并列',pct(t.tie_share)],['整轮无可比对',pct(t.no_contrast)],['方向相反',pct(t.reversed_direction)]];
 get('facts').innerHTML=facts.map(([a,b])=>`<dt>${a}</dt><dd>${b}</dd>`).join('');
 const split=[t.better_than_comparator,t.equal_to_comparator,t.worse_than_comparator];
 get('stack').innerHTML=split.map((v,i)=>`<span style="width:${v*100}%;background:${['#91dfc9','#c1ccd5','#efac8d'][i]}"></span>`).join('');
 get('breakdown').innerHTML=split.map((v,i)=>`<span>${['胜','平','负'][i]} ${pct(v)}</span>`).join('');
 const [a,b,c,h]=d.scenarios[get('scenario').value];
 get('assumption').textContent=`评分与真值相关系数 ${a.toFixed(2)}　随机噪声标准差 ${b}　持续偏移幅度 ${c}　取整步长 ${h}`;
 get('sameTitle').textContent='总量相同的组合 · '+t.readings+' 个读数单位';
 get('same').innerHTML=rows.filter(a=>a.readings===t.readings).sort((a,b)=>a.n-b.n).map(a=>`<tr class="${a.n===n?'selected':''}"><td>${a.n} × ${a.repeats}</td><td>${pct(a.detection)}</td><td>${pct(a.mean_concordance)}</td><td>${pct(a.better_than_comparator)}</td><td>${pct(a.reversed_direction)}</td></tr>`).join('');
 chart();
}
function bars(id,rows,scale){
 get(id).innerHTML=rows.map(([label,v,color])=>`<div class="bar"><span>${label}</span><div class="track"><span class="fill" style="background:${color};width:${100*v/scale}%"></span></div><strong>${pct(v)}</strong></div>`).join('');
}
function falseAlarm(){
 const t=d.null.find(a=>a.n===+get('nullN').value),m=get('mode').value;
 bars('falseAlarm',[['预先指定一项',t[m+'single'],colors[0]],['五项择优',t[m+'any_five'],colors[2]],['五项校正后',t[m+'bonferroni'],colors[1]]],.25);
 get('nullNote').textContent=`条长以 25% 为满格。无并列时，单项检验的 ${t.n*(t.n-1)/2} 对中至少要有 ${t.min_correct} 对同向才达到显著。离散检验的实际误报率随样本数波动。`;
}
function nuisance(){
 const t=d.shared_nuisance.find(a=>a.n===+get('blockN').value);
 bars('nuisance',[['合并检验模拟',t.pooled_rejection,colors[2]],['组内检验模拟',t.within_group_rejection,colors[0]],['组内精确概率',t.exact_within_group,colors[1]]],1);
}
controls();update();falseAlarm();nuisance();
window.addEventListener('resize',chart);
</script>
</body>
</html>
"""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=DEFAULT)
    print(render(parser.parse_args().folder))
