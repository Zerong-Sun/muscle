"""Two panels with independent scales. Left uses same-seed trace, right uses isolated timing."""
import sys,csv
from pathlib import Path
d=Path(sys.argv[1])
def table(name):
    with (d/(name+'.csv')).open() as f:return list(csv.DictReader(f))
trace={r['variant']:r for r in table('live')}
timing={r['target']:r for r in table('bench_paired') if r['reference']=='ordered' and r['metric']=='wall_s'}
svg=['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 940 447" role="img" aria-labelledby="title desc">
<title id="title">预裁剪减少的距离判断与端到端耗时变化</title>
<desc id="desc">五种几何预裁剪方案均减少完整三维距离计算，进程耗时仅小幅变化。两图使用不同刻度，右图标出配对节省的四分位区间。</desc>
<rect width="940" height="447" fill="#F5F6F9"/>
<style>text{font-family:'PingFang SC','Noto Sans CJK SC',sans-serif;font-size:15px;fill:#242633}.axis{fill:#565E72;font-size:14px}.h{font:600 25px 'Songti SC',serif}.s{font-weight:600;font-size:17px}</style>
<text x="32" y="43" class="h">跳过的候选组越多，端到端收益未必越大</text>
<text x="32" y="75" class="axis">左图按 1,006 次力调用统计。右图是独立 1 ps 计时的 8 轮配对降幅，正值表示更快。</text>
<text x="195" y="122" class="s">力循环跳过的候选组（%）</text><text x="568" y="122" class="s">进程耗时降幅（%）</text>''']
for left,scale,ts in [(195,11,range(0,21,5)),(743,33,range(-5,4))]:
    for t in ts:
        x=left+scale*t
        svg.append(f'<path d="M{x} 145v206" stroke="{("#565E72" if t==0 else "#BDC1CD")}" stroke-width="{1.2 if t==0 else .65}"/><text class="axis" x="{x}" y="374" text-anchor="middle">{t}</text>')
for i,(v,desc) in enumerate([('scratch','分批压紧'),('simd','窄步长缓存'),('block','复用建表，分批'),('wide','宽步长缓存'),('reuse','复用建表，缓存')]):
    y=165+41*i
    g=float(trace[v]['skipped_pct'])
    l,m,h=[float(timing[v][k+'_saved_pct']) for k in ['q25','median','q75']]
    color='#A6473B' if i==0 else '#565E72'
    svg.append(f'''<text x="32" y="{y+5}">{desc}</text>
<path d="M195 {y}h{g*11:.2f}" stroke="{color}" stroke-width="13"/>
<text x="{206+g*11:.1f}" y="{y+5}">{g:.2f}</text>
<path d="M{743+l*33:.2f} {y}H{743+h*33:.2f}" stroke="{color}" stroke-width="2.2"/>
<circle cx="{743+m*33:.2f}" cy="{y}" r="5" fill="{color}"/>
<text x="898" y="{y+5}" text-anchor="end">{m:+.2f}</text>''')
svg.append('''<path d="M32 395h872" stroke="#BDC1CD"/>
<text x="32" y="425" class="axis">左图未扣除建表新增的距离计算。右图圆点为中位数，横线为四分位区间。两幅图刻度不同。</text></svg>''')
(d/'pruning.svg').write_text('\n'.join(svg))
