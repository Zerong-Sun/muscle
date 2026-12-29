"""Display every held-out process pair, including outliers."""
import math
from stats14 import read

def render(out):
    runs=read(out/'pairs.csv')
    rows=[r for r in read(out/'times.csv') if r['stage'] in ('confirm','sustained') and r['metric']=='wall_s']
    panels=[]
    for r in rows:
        points=[float(s['pct']) for s in runs if all(r[k]==s[k] for k in ('ref','arm','stage','metric'))]
        assert len(points)==int(r['n'])
        panels.append((r,points))
    allpts=[v for _,p in panels for v in p]+[0]
    tick=max(1,math.ceil((max(allpts)-min(allpts))/8))
    lo=min(-tick,math.floor(min(allpts)/tick)*tick)
    hi=max(tick,math.ceil(max(allpts)/tick)*tick)
    def x(val):
        return 315+555*(float(val)-lo)/(hi-lo)
    svg=['''<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="615" viewBox="0 0 1060 615" role="img" aria-labelledby="title desc">
<title id="title">相同初速下进程时间的配对变化</title>
<desc id="desc">每行先列候选版本，再列对照。菱形是中位数，横线为 95% 区间，圆点是各个种子。负值表示更快。</desc>
<rect width="1060" height="615" fill="#F5F6F9"/>
<g fill="#242633" font-size="17" font-family="PingFang SC,Noto Sans CJK SC,sans-serif">
<text x="30" y="44" font-size="26" font-weight="600" font-family="Songti SC,Noto Serif CJK SC,serif">分块合并电荷能否缩短完整进程时间</text>
<text x="30" y="80" fill="#565E72">Apple M2 Pro · Villin · 负值表示耗时减少，零线右侧表示变慢</text>
<text x="30" y="122">时长</text><text x="99" y="122">候选 / 对照</text>
<text x="1020" y="122" text-anchor="end">中位数</text>''']
    for i in range(lo,hi+1,tick):
        color='#565E72' if i==0 else '#BDC1CD'
        svg.append(f'<path d="M{x(i):.2f} 139V538" stroke="{color}"/><text x="{x(i):.2f}" y="122" text-anchor="middle">{i}%</text>')
    for j,(r,points) in enumerate(panels):
        y=182+j*65+(12 if j>2 else 0)
        duration=10 if r['stage']=='confirm' else 50
        col='#A6473B' if r['ref']=='largeSort' else '#242633'
        a,b,v=[float(r[k]) for k in ('low95','high95','paired_pct')]
        svg.append(f'<text x="30" y="{y}">{duration} ps</text><text x="99" y="{y}">{r["arm"]} / {r["ref"]}</text>')
        for k,p in enumerate(points):
            svg.append(f'<circle cx="{x(p):.2f}" cy="{y-12-k%3*7}" r="3.6" fill="#565E72" opacity="0.75"/>')
        svg.append(f'<path d="M{x(a):.2f} {y+4}H{x(b):.2f}" stroke="{col}" stroke-width="4"/>')
        svg.append(f'<path d="M{x(v):.2f} {y-4}l8 8-8 8-8-8Z" fill="{col}"/>')
        svg.append(f'<text x="1020" y="{y+5}" text-anchor="end" fill="{col}">{v:+.2f}%</text>')
    svg.append('''<text x="30" y="579" fill="#565E72">圆点为各组种子，菱形为中位数，横线为 95% 重采样区间。数据来自 confirm.csv 和 sustained.csv。</text>
</g></svg>''')
    (out/'timing.svg').write_text('\n'.join(svg)+'\n')
