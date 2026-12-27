"""Create the report's two-panel graph from individual energy observations."""
import numpy as np,csv
from pathlib import Path
out=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 502" width="1000" height="502" role="img" aria-labelledby="title desc">',
     '<title id="title">两个初速度种子在 1 ns 内的总能量变化</title>',
     '<desc id="desc">上半图叠加原版和两种优化的能量变化。下半图放大同种子下性能组合与原版的差值。</desc>',
     '<rect width="1000" height="502" fill="#F5F6F9"/>',
     '<g font-family="PingFang SC,Noto Sans CJK SC,sans-serif" font-size="16" fill="#242633">']
def text(x,y,s,anchor='start',size=16):
    out.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}">{s}</text>')
def line(x,y,a,b,c='#BDC1CD'):
    out.append(f'<path d="M{x} {y}L{a} {b}" stroke="{c}" fill="none"/>')
def curve(x,y,base,scale,color,dash):
    p=' '.join(f'{x+v*0.37:.1f},{base-w*scale:.2f}' for v,w in zip(t,y))
    out.append(f'<polyline points="{p}" stroke="{color}" stroke-width="2.6" stroke-dasharray="{dash}" fill="none"/>')
fast='wg128-narrow-dual-wide'
text(24,34,'相对起点的总能量变化（kJ/mol）',size=20)
for x,label,c,dash in [(480,'原版','#242633','none'),(590,'性能组合','#565E72','6 5'),(755,'组合加水约束修正','#A6473B','none')]:
    out.append(f'<path d="M{x} 28h35" stroke="{c}" stroke-width="3" stroke-dasharray="{dash}"/>')
    text(x+43,34,label)
text(24,325,'性能组合减去原版的能量变化（kJ/mol）',size=18)
data={}
for seed in (101,202):
    for v in ('stock',fast,fast+'-center'):
        times,energy=np.loadtxt(f'ns_{v}_{seed}.csv',skiprows=1,delimiter=',',usecols=(1,4),unpack=True)
        assert len(times)==2001
        t=times[:-1].reshape(-1,20).mean(axis=1)
        data[seed,v]=(energy[:-1].reshape(-1,20).mean(axis=1)-energy[0])
limit=max(10,int(np.ceil(max(np.max(abs(data[i,fast]-data[i,'stock'])) for i in [101,202])/5))*5)
for seed,x in [(101,80),(202,565)]:
    text(x+185,68,f'种子 {seed}','middle',18)
    for n in [0,200,400,600]:
        y=275-n*.29
        line(x,y,x+370,y)
        text(x-11,y+5,n,'end')
    for n in [-limit,0,limit]:
        y=399-n*49/limit
        line(x,y,x+370,y)
        text(x-11,y+5,n,'end')
    for i in range(5):
        text(x+i*92.5,475,str(i*250),'middle')
    curve(x,data[seed,'stock'],275,.29,'#242633','none')
    curve(x,data[seed,fast],275,.29,'#565E72','5 5')
    curve(x,data[seed,fast+'-center'],275,.29,'#A6473B','none')
    curve(x,data[seed,fast]-data[seed,'stock'],399,49/limit,'#565E72','none')
text(500,495,'模拟时间（ps）','middle')
out.append('</g></svg>')
Path('energy.svg').write_text('\n'.join(out)+'\n')
