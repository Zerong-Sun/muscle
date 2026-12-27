"""Draw 1 ps block means relative to each trajectory's initial total energy."""
import numpy as np
from pathlib import Path
import sys
d=Path(sys.argv[1])
v=['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 630" role="img" aria-labelledby="t desc">
<title id="t">三个速度种子下的总能量变化</title>
<desc id="desc">每个面板显示同一个初始速度下基线和距离分桶轨迹相对初始总能量的每皮秒均值。三对曲线没有一致的单调走势。</desc>
<rect width="900" height="630" fill="#F5F6F9"/>
<style>text{fill:#565E72;font:15px 'PingFang SC','Noto Sans CJK SC',sans-serif}.h{font:600 24px 'Songti SC',serif;fill:#242633}.b{fill:#242633;font-size:16px}</style>
<text x="34" y="39" class="h">50 ps 内的能量变化</text>
<text x="34" y="69">ΔE（kJ/mol），按 1 ps 分组取平均</text>
<path stroke="#242633" stroke-width="2.5" d="M550 42h39"/><text x="600" y="47" class="b">直接索引</text>
<path stroke="#A6473B" stroke-width="2.5" d="M710 42h39" stroke-dasharray="7 4"/><text x="760" y="47" class="b">距离分桶</text>''']
for row,seed in enumerate((101,202,303)):
    y=159+164*row
    v.append(f'<text x="32" y="{y+5}" class="b">种子 {seed}</text>')
    for tick in (-10,0,10):
        line=y-tick*5.7
        v.append(f'<path d="M164 {line}h690" stroke="#BDC1CD" stroke-width="{1.6 if tick==0 else 0.6}"/><text x="149" y="{line+5}" text-anchor="end">{tick}</text>')
    for mode,color,dash in [('indexed','#242633','none'),('shells','#A6473B','7 4')]:
        e=np.loadtxt(d/f'long_{mode}_{seed}.csv',delimiter=',',skiprows=1)[:,-1]
        avg=(e[1:]-e[0]).reshape(50,10).mean(axis=1)
        points=' '.join(f'{164+(i+.5)*13.8:.1f},{y-float(a)*5.7:.2f}' for i,a in enumerate(avg))
        v.append(f'<polyline fill="none" stroke="{color}" stroke-dasharray="{dash}" stroke-width="2.3" points="{points}"/>')
for i in range(6):
    v.append(f'<text x="{164+138*i}" y="586" text-anchor="middle">{i*10}</text>')
v.append('<text x="509" y="616" text-anchor="middle">模拟时间（ps）</text></svg>')
(d/'energy.svg').write_text('\n'.join(v))
