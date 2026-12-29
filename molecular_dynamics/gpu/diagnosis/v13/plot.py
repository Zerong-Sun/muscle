"""A common scale for the signed energy slopes of the five matching seed triples."""
import math
from report import read


def render(root,out):
    rows=read(root/'drift.csv')
    seeds=[101,202,303,404,505]
    arms=['V12','V12_split','B-normal_split']
    values={(int(r['seed']),r['arm']):float(r['slope']) for r in rows if r['start_ps']=='0'}
    span=max(1,math.ceil(max(abs(x) for x in values.values())))
    def x(value):
        return 506+276*value/span
    marks=['''<svg xmlns="http://www.w3.org/2000/svg" width="1020" height="834" viewBox="0 0 1020 834" role="img" aria-labelledby="title desc">
<title id="title">五组初速下的能量漂移</title>
<desc id="desc">每个种子各比较三个版本。横坐标是带符号斜率，距离零点越近，绝对漂移越小。</desc>
<rect width="1020" height="834" fill="#F5F6F9"/>
<g font-family="PingFang SC,Noto Sans CJK SC,sans-serif" font-size="18" fill="#242633">
<text x="32" y="43" font-family="Songti SC,Noto Serif CJK SC,serif" font-size="26" font-weight="600">同一初态下，哪一版的能量斜率更接近零</text>
<text x="32" y="79" fill="#565E72">Villin · 2 fs · 每条轨迹 1 ns · 单位 kJ/(mol·ns)</text>''']
    for value in [-span,-span/2,0,span/2,span]:
        color='#565E72' if value==0 else '#BDC1CD'
        marks.append(f'<path d="M{x(value)} 126V781" stroke="{color}" stroke-width="1"/>')
        marks.append(f'<text x="{x(value)}" y="116" text-anchor="middle">{value:g}</text>')
    for group,seed in enumerate(seeds):
        y=154+132*group
        marks.append(f'<text x="32" y="{y+41}" font-weight="600">{seed}</text>')
        for i,(arm,name) in enumerate(zip(arms,['V12','V13','V13Q'])):
            slope=values[seed,arm]
            cy=y+i*35
            cx=x(slope)
            color=['#565E72','#242633','#A6473B'][i]
            marks.append(f'<text x="106" y="{cy+6}">{name}</text>')
            marks.append(f'<path d="M506 {cy}H{cx:.3f}" stroke="{color}" stroke-width="3"/>')
            if i==0:
                marks.append(f'<circle cx="{cx}" cy="{cy}" r="6" fill="{color}"/>')
            elif i==1:
                marks.append(f'<rect x="{cx-6}" y="{cy-6}" width="12" height="12" fill="{color}"/>')
            else:
                marks.append(f'<path d="M{cx} {cy-8}l8 8-8 8-8-8Z" fill="{color}"/>')
            marks.append(f'<text x="946" y="{cy+6}" fill="{color}" text-anchor="end">{slope:+.3f}</text>')
        if group<len(seeds)-1:
            marks.append(f'<path d="M30 {y+101}H990" stroke="#BDC1CD"/>')
    marks.append('<text x="32" y="814" fill="#565E72" font-size="16">数据来自 drift.csv。每行对应一个初速种子的一条轨迹，正负号表示总能量的变化方向。</text></g></svg>')
    (out/'drift.svg').write_text('\n'.join(marks)+'\n')
