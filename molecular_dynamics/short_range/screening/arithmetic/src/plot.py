"""SVG of paired time savings. Lines span Q1–Q3, markers denote medians."""
from pathlib import Path
import csv,sys,math
d=Path(sys.argv[1])
def rows(name):
    with (d/(name+'.csv')).open() as f:return list(csv.DictReader(f))
data={('direct',r['variant']):r for r in rows('direct') if r['variant']!='ordered'}
data.update({(r['suite'],r['variant']):r for r in rows('paired') if r['metric']=='wall_s' and r['base']=='ordered'})
names=[('sum','力归约'),('load','双值查表'),('spec','固定条件'),('mask','LJ 掩码'),('lj','条件与掩码'),('combo','组合版'),('unroll','组合加展开'),('nr1only','单轮牛顿'),('nr1','组合改单轮')]
fg='#242633';muted='#565E72';grid='#BDC1CD';red='#A6473B'
s=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 860 704" role="img" aria-labelledby="t desc">',
   '<title id="t">各改动相对保序版的耗时降幅</title><desc id="desc">圆点表示固定构象直接力，方块表示一皮秒完整模拟进程。短线表示四分位区间。</desc>',
   '<rect width="860" height="704" fill="#F5F6F9"/>','<g font-family="PingFang SC, Noto Sans CJK SC, sans-serif">']
def text(x,y,value,size=17,c=fg,anchor='start',other=''):
    s.append(f'<text x="{x}" y="{y}" fill="{c}" font-size="{size}" text-anchor="{anchor}" {other}>{value}</text>')
def line(x1,y1,x2,y2,color=grid,w=1):
    s.append(f'<path d="M {x1} {y1} L {x2} {y2}" stroke="{color}" stroke-width="{w}" fill="none"/>')
def marker(x,y,c,square):
    s.append(f'<rect x="{x-4}" y="{y-4}" width="8" height="8" fill="{c}"/>' if square else f'<circle cx="{x}" cy="{y}" r="4.8" fill="{c}"/>')
text(30,47,'直接力计算与完整模拟各省了多少时间',26,other='font-family="Songti SC, Noto Serif CJK SC, serif" font-weight="600"')
text(30,80,'相对保序版的配对耗时降幅，单位为 %。标记为中位数，横线覆盖中间 50% 的轮次。',16,muted)
marker(36,113,fg,False);text(51,119,'固定构象直接力，31 轮',16)
marker(295,113,muted,True);text(310,119,'1 ps 完整进程，10 轮',16,muted)
text(693,145,'直接力',15,muted,'middle');text(791,145,'完整进程',15,muted,'middle')
a=[float(data[k,v][p+'_pct_saved']) for v,_ in names for k in ('direct','bench') for p in ('q25','q75')]
step=max(5,5*math.ceil((max(0,max(a))-min(0,min(a)))/30))
lo=min(-step,step*math.floor(min(a)/step));hi=max(step,step*math.ceil(max(a)/step))
def xx(v):return round(165+(v-lo)*457/(hi-lo),2)
for i in range(lo,hi+1,step):
    line(xx(i),157,xx(i),622,muted if i==0 else grid,1.6 if i==0 else 0.8)
    text(xx(i),145,str(i),14,muted,'middle')
for i,(v,title) in enumerate(names):
    y=183+51*i
    if i in (5,7):line(28,y-25,832,y-25)
    text(30,y+6,title,17,red if v=='combo' else fg)
    for j,k in enumerate(('direct','bench')):
        q1,m,q3=[float(data[k,v][p+'_pct_saved']) for p in ('q25','median','q75')]
        c=red if v=='combo' else [fg,muted][j]
        yy=y+(-7 if j==0 else 7)
        line(xx(q1),yy,xx(q3),yy,c,2)
        marker(xx(m),yy,c,j)
        text(693+98*j,y+6,f'{m:+.1f}%',17,c,'middle')
line(28,628,832,628)
text(30,655,'负值表示耗时增加。末两行减少了一轮倒平方根精化，会改变力和能量。',15,muted)
text(30,681,'来源为 2026-12-27 的 direct_times.csv 和 bench.csv，Apple M2 Pro，四线程。',14,muted)
s.append('</g></svg>')
(d/'performance.svg').write_text('\n'.join(s)+'\n')
# Aligned 25 ps bin means and short-time separation, sampled at different cadences.
s=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 860 760" role="img" aria-labelledby="title desc">',
   '<title id="title">能量变化和坐标分离</title><desc id="desc">上图将 1 ns 总能量每 25 ps 分箱求均值。下图给出单轮精化相对保序版的最小镜像位移，横轴为时间，纵轴为均方根位移。</desc>',
   '<rect width="860" height="760" fill="#F5F6F9"/>','<g font-family="PingFang SC, Noto Sans CJK SC, sans-serif">']
def heading(y,label):
    text(30,y,label,26,other='font-family="Songti SC, Noto Serif CJK SC, serif" font-weight="600"')
def curve(points,c):
    co=' '.join(f'{x:.2f},{y:.2f}' for x,y in points)
    s.append(f'<polyline points="{co}" stroke="{c}" stroke-width="2.5" fill="none" stroke-linejoin="round"/>')
def key(x,y,c,label):
    line(x,y,x+25,y,c,3);text(x+35,y+6,label,16,c)
heading(44,'总能量相对各自初值的变化')
key(34,77,fg,'保序版与组合版重合');key(289,77,red,'单轮精化组合')
text(823,83,'每 25 ps 取均值，kJ/mol',15,muted,'end')
def bins(name):
    y=[float(r['total']) for r in rows(name)]
    assert len(y)==2001
    return [sum(y[i+1:i+51])/50-y[0] for i in range(0,2000,50)]
e1,e2=bins('ns_combo_101'),bins('ns_nr1_101')
values=e1+e2+[0]
step=max(1,math.ceil((max(values)-min(values))/5))
lo=math.floor(min(values)/step)*step;hi=math.ceil(max(values)/step)*step
def y1(v):return 310-(v-lo)*191/(hi-lo)
for i in range(lo,hi+1,step):
    y=y1(i)
    line(90,y,810,y,muted if i==0 else grid)
    text(76,y+5,str(i),14,muted,'end')
for i in range(0,1001,200):
    text(90+i*.72,335,str(i),14,muted,'middle')
for a,c in [(e1,fg),(e2,red)]:curve([(99+i*18,y1(v)) for i,v in enumerate(a)],c)
text(450,359,'模拟时间（ps）',15,muted,'middle')
heading(407,'单轮精化相对于保序版的坐标偏差')
key(34,441,red,'全部原子');key(206,441,fg,'蛋白质 Cα')
text(823,447,'最小镜像位移的均方根，nm',15,muted,'end')
def y2(v):return 472-20*math.log10(v)
def x2(v):return 90+180*(math.log10(v)+3)
for v in range(-10,1,2):
    y=472-20*v
    line(90,y,810,y)
    text(76,y+5,'1' if not v else f'1e{v}',14,muted,'end')
for v in [.001,.01,.1,1,10]:text(x2(v),696,str(v),14,muted,'middle')
r=rows('separation_nr1')[1:]
for k,c in [('rms_nm',red),('ca_rms_nm',fg)]:
    pts=[(x2(float(t['ps'])),y2(float(t[k]))) for t in r]
    curve(pts,c)
    for x,y in pts:s.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="2.6" fill="{c}"/>')
text(450,718,'模拟时间（ps），双对数坐标',15,muted,'middle')
text(30,744,'来源为 2026-12-27 的 1 ns 记录和前 10 ps 重跑。组合版位移差为零，未画入对数坐标。',14,muted)
s.append('</g></svg>')
(d/'stability.svg').write_text('\n'.join(s)+'\n')
