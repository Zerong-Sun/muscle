"""Eight independent lines per version with 10 ps block averages for display."""
from pathlib import Path
import sys

import numpy as np

from energy_report import ALL, V9, V10, read, trace


def plot(source):
    curves = {}
    for v in (V9,V10):
        values = []
        for seed in ALL:
            e = np.array([float(r['total_kJ_mol']) for r in read(trace(source,seed,v))])
            values.append((e[1:]-e[0]).reshape(100,20).mean(axis=1))
        curves[v] = np.array(values)
        assert curves[v].min()>-20 and curves[v].max()<140

    def path(y):
        return ' '.join(f'{100+8*(i+.525):.1f},{380-2.4*value:.2f}' for i,value in enumerate(y))

    lines = ['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 520" role="img" aria-labelledby="title desc">
<title id="title">八种子总能量变化，V10 的上升趋势较缓</title>
<desc id="desc">横轴为时间，纵轴为相对初态的总能量变化。细线为各个种子，粗线为八个种子的均值。每十皮秒分组平均。</desc>
<rect width="1000" height="520" fill="#F5F6F9"/>
<g font-family="PingFang SC,Noto Sans CJK SC,sans-serif" font-size="20" fill="#565E72">
<text x="100" y="36">相对初态的总能量变化（kJ/mol）</text>''']
    for tick in range(-20,121,20):
        y = 380-2.4*tick
        lines.append(f'<path d="M100 {y}H900" stroke="#BDC1CD"/>')
        lines.append(f'<text x="80" y="{y+7}" text-anchor="end">{tick}</text>')
    for tick in range(0,1001,200):
        lines.append(f'<text x="{100+.8*tick}" y="462" text-anchor="middle">{tick}</text>')
    lines.append('<text x="500" y="500" text-anchor="middle">模拟时间（ps）</text>')
    for v,label,color in [(V9,'V9','#565E72'),(V10,'V10','#A6473B')]:
        lines.append(f'<g fill="none" stroke="{color}" stroke-linejoin="round">')
        for y in curves[v]:
            lines.append(f'<polyline points="{path(y)}" opacity=".25" stroke-width="1.5"/>')
        mean = curves[v].mean(axis=0)
        lines.append(f'<polyline points="{path(mean)}" stroke-width="4"/></g>')
        lines.append(f'<text x="919" y="{387-2.4*mean[-1]:.2f}" fill="{color}" font-weight="600">{label}</text>')
    return '\n'.join(lines+['</g></svg>',''])


if __name__=='__main__':
    print(plot(Path(sys.argv[1])),end='')
