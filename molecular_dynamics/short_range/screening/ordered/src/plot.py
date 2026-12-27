"""Show a single common time series only after the numeric and state checks pass."""
from pathlib import Path
import numpy as np
import sys,csv
d=Path(sys.argv[1])
a,b=[d/f'ns_{k}_101.csv' for k in ('fixed','ordered')]
assert a.read_bytes()==b.read_bytes()
e=np.loadtxt(a,skiprows=1,delimiter=',',usecols=4)
assert len(e)==2001
t=np.arange(len(e))*0.5
e-=e[0]
b,a=np.polyfit(t,e,1)
avg=e[1:].reshape(-1,10).mean(axis=1)
low=5*int(np.floor(min(e)/5))
high=5*int(np.ceil(max(e)/5))
step=5 if high-low<=40 else 10
x=lambda z:94+0.75*z
y=lambda z:355-245*(z-low)/(high-low)
v=['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 490" role="img" aria-labelledby="title desc">
<title id="title">保序裁剪与固定调度基线的总能量</title>
<desc id="desc">两条轨迹在全部 2001 个记录点的能量逐位相同。灰点是单次采样，深线是五皮秒平均值，虚线是全程拟合。</desc>
<rect width="920" height="490" fill="#F5F6F9"/>
<style>text{fill:#565E72;font:15px 'PingFang SC','Noto Sans CJK SC',sans-serif}.head{fill:#242633;font:600 25px 'Songti SC',serif}.note{font-size:14px}</style>
<text x="38" y="44" class="head">两版在 1 ns 内记录了相同的能量序列</text>
<text x="38" y="81">相对起点的总能量（kJ/mol）</text>
<circle cx="464" cy="75" r="3.5" fill="#565E72" opacity=".55"/><text x="476" y="81">每 0.5 ps 采样</text>
<path d="M603 75h30" stroke="#242633" stroke-width="2"/><text x="642" y="81">5 ps 均值</text>
<path d="M741 75h30" stroke="#A6473B" stroke-width="2.3" stroke-dasharray="6 3"/><text x="781" y="81">全程拟合</text>''']
for tick in range(low,high+1,step):
    v.append(f'<path d="M94 {y(tick):.1f}h750" stroke="#BDC1CD"/><text x="78" y="{y(tick)+5:.1f}" text-anchor="end">{tick}</text>')
for tick in range(0,1001,100):
    v.append(f'<text x="{x(tick)}" y="385" text-anchor="middle">{tick}</text>')
for i,z in enumerate(e):
    v.append(f'<circle cx="{x(i/2):.2f}" cy="{y(z):.2f}" r="1.5" fill="#565E72" opacity="0.36"/>')
points=' '.join(f'{x(5*i+2.75):.2f},{y(z):.2f}' for i,z in enumerate(avg))
v.append(f'''<polyline points="{points}" fill="none" stroke="#242633" stroke-width="1.8"/>
<path d="M94 {y(a):.2f} L844 {y(a+b*1000):.2f}" stroke="#A6473B" stroke-width="2.3" stroke-dasharray="7 4"/>
<text x="469" y="419" text-anchor="middle">模拟时间（ps）</text>
<text class="note" x="38" y="460">两版共用一条曲线。种子 101，固定体积，2 fs 步长。全程斜率为 {b:+.6f} kJ·mol⁻¹·ps⁻¹。</text></svg>''')
(d/'energy.svg').write_text('\n'.join(v))
