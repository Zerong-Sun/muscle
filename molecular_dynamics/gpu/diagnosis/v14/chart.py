"""Recreate raw paired process changes and intervals from the repeated panels."""
import math
from pathlib import Path
from stats14 import read


def render(src,out):
    panels=[]
    times=read(out/'times.csv')
    for stage,duration in [('repeat10',10),('repeat20',20)]:
        runs=read(src/(stage+'.csv'))
        for arm,label in [('tickfive','V14'),('rarefine','V14F')]:
            t=next(x for x in times if x['stage']==stage and x['arm']==arm and x['metric']=='wall_s')
            raw={(x['arm'],int(x['round'])):float(x['wall_s']) for x in runs}
            changes=[(raw[arm,i]/raw['V13',i]-1)*100 for i in range(int(t['n']))]
            panels.append((label,duration,changes,*[float(t[k]) for k in ('paired_pct','low95','high95')]))
    points=[v for p in panels for v in p[2]]
    tick=max(1,math.ceil((max(0,max(points))-min(0,min(points)))/8))
    low=min(-tick,math.floor(min(points)/tick)*tick)
    high=max(tick,math.ceil(max(points)/tick)*tick)
    def x(v):
        return 180+630*(v-low)/(high-low)
    svg=['''<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="514" viewBox="0 0 1040 514" role="img" aria-labelledby="title desc">
<title id="title">复测中同种子进程耗时相对 V13 的变化</title>
<desc id="desc">圆点为各组，菱形为配对中位数，粗线为按种子重采样的 95% 区间。负数表示用时减少。</desc>
<rect width="1040" height="514" fill="#F5F6F9"/>
<g fill="#242633" font-size="17" font-family="PingFang SC,Noto Sans CJK SC,sans-serif">
<text x="32" y="46" font-size="27" font-weight="600" font-family="Songti SC,Noto Serif CJK SC,serif">每组复测的进程时间相对 V13 变化了多少</text>
<text x="32" y="83" fill="#565E72">Apple M2 Pro · Villin · 相同初速配对 · 负数表示耗时减少</text>
<text x="984" y="125" text-anchor="end">配对中位数</text>''']
    for i in range(low,high+1,tick):
        color='#565E72' if i==0 else '#BDC1CD'
        svg.append(f'<path d="M{x(i):.2f} 142V432" stroke="{color}"/><text x="{x(i):.2f}" y="125" text-anchor="middle">{i}%</text>')
    for k,(label,duration,values,mid,a,b) in enumerate(panels):
        col='#A6473B' if label=='V14' else '#242633'
        y=183+k*71
        svg.append(f'<text x="32" y="{y}">{duration} ps</text><text x="99" y="{y}" font-weight="600">{label}</text>')
        for j,d in enumerate(values):
            svg.append(f'<circle cx="{x(d):.2f}" cy="{y-14-j%3*6}" r="3.8" fill="#565E72" opacity="0.72"/>')
        svg.append(f'<path d="M{x(a):.2f} {y+3}H{x(b):.2f}" stroke-width="4" stroke="{col}"/>')
        svg.append(f'<path d="M{x(mid):.2f} {y-5}l8 8-8 8-8-8Z" fill="{col}"/>')
        svg.append(f'<text x="984" y="{y+5}" text-anchor="end" fill="{col}">{mid:+.2f}%</text>')
    svg.append('''<text x="32" y="475" fill="#565E72">圆点代表单组测量，菱形代表中位数，粗线为 95% 重采样区间。数据来自 repeat10.csv 和 repeat20.csv。</text>
</g></svg>''')
    (out/'timing.svg').write_text('\n'.join(svg)+'\n')
