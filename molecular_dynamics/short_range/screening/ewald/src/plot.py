"""Two offline figures showing paired timings, force accuracy and long-run energy."""
from pathlib import Path
import sys,csv,math
d=Path(sys.argv[1])
old=Path(__file__).resolve().parents[2]/'arithmetic/results/v1'
def rows(name,folder=d):
    with (folder/(name+'.csv')).open() as f:return list(csv.DictReader(f))
fg='#242633';muted='#565E72';grid='#BDC1CD';red='#A6473B'
def start(h,title,desc):
    global s
    s=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 {h}" role="img" aria-labelledby="title desc">',
       f'<title id="title">{title}</title><desc id="desc">{desc}</desc>',
       f'<rect width="900" height="{h}" fill="#F5F6F9"/>','<g font-family="PingFang SC, Noto Sans CJK SC, sans-serif">']
    heading(46,title)
def text(x,y,v,size=17,c=fg,anchor='start',extra=''):
    s.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{c}" text-anchor="{anchor}" {extra}>{v}</text>')
def heading(y,title):
    text(30,y,title,26,extra='font-family="Songti SC, Noto Serif CJK SC, serif" font-weight="600"')
def line(a,b,c,e,col=grid,w=1,extra=''):
    s.append(f'<path d="M{a} {b} L{c} {e}" stroke="{col}" stroke-width="{w}" fill="none" {extra}/>')
def dot(x,y,c,r=4.7):s.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}"/>')
def finish(name):
    (d/name).write_text('\n'.join(s+['</g></svg>'])+'\n')
def xx(x):return round(221+340*(x-lo)/(hi-lo),2)
start(895,'去掉查表后，哪些方案真正省时','左侧是 1 ps 与 3 ps 完整进程的配对耗时降幅，右侧是相对双精度屏蔽因子的最大相对力误差，以及循环中两类读取的合计。')
text(30,80,'点为相对保序组合版的配对降幅中位数，线段为中间 50% 的轮次。负值表示变慢。',16,muted)
data={(r['suite'],r['variant']):r for r in rows('paired') if r['base']=='combo' and r['metric']=='wall_s'}
lab=[('tabledual','查表拆循环'),('plain','普通 17 次'),('horner','变换 13 次单链'),('split','变换 13 次双链'),('ratio','5/5 有理式'),('square','平方还原 11 次'),('dual','11 次拆循环'),('compact','降至 9 次'),('joint','力与势能都平方'),('tight','进一步压紧系数'),('ratio','5/5 有理式'),('joint','联合多项式'),('hybrid','混合版')]
pts={i:[float(data[('bench' if i<10 else 'follow'),v][k+'_pct']) for k in ('q25','median','q75')] for i,(v,_) in enumerate(lab)}
z=[0]+[a for p in pts.values() for a in p]
step=max(1,math.ceil((max(z)-min(z))/6))
lo=min(-step,math.floor(min(z)/step)*step);hi=max(step,math.ceil(max(z)/step)*step)
force={r['variant']:float(r['max_l2_ref']) for r in rows('audit')}
mem={r['variant']:float(r['sum_two_MiB']) for r in rows('traffic')}
for x,v in [(390,'进程耗时降幅（%）'),(675,'相对力误差'),(813,'两类读取合计')]:text(x,119,v,16,muted,'middle')
for x,v in [(675,'× 10⁻⁷'),(813,'MiB / 调用')]:text(x,143,v,14,muted,'middle')
for i in range(lo,hi+1,step):
    text(xx(i),143,i,14,muted,'middle')
    line(xx(i),184,xx(i),627,muted if i==0 else grid)
    line(xx(i),668,xx(i),797,muted if i==0 else grid)
text(30,169,'1 ps 初筛',16,muted)
text(30,654,'3 ps 追加复测',16,muted)
for i,(v,n) in enumerate(lab):
    y=204+45*i+(32 if i>=10 else 0)
    c=red if v=='hybrid' else fg
    text(30,y+5,n,16,c)
    a,m,b=pts[i]
    line(xx(a),y,xx(b),y,c,2);dot(xx(m),y,c)
    text(620,y+5,f'{m:+.1f}',15,c,'end')
    text(675,y+5,f'{force[v]*1e7:.2f}',16,c,'middle')
    text(813,y+5,(f'{mem[v]:.3f}' if v=='hybrid' else f'{mem[v]:.2f}'),16,c,'middle')
line(30,811,870,811)
text(30,841,'力误差取 100 帧对照的最大值。读取量只计 Ewald 力表和编译器标出的栈重读。',15,muted)
text(30,870,'来源为 2026-12-27 的 paired.csv、audit.csv 和 traffic.csv，Apple M2 Pro，四线程计时。',14,muted)
finish('tradeoffs.svg')
start(719,'1 ns 能量变化与同轨迹势能差','上图为每 25 ps 的分组均值，下图为两种势能近似在相同坐标下的差值。')
def curve(pts,c,style):
    path=' '.join(f'{x:.2f},{y:.2f}' for x,y in pts)
    s.append(f'<polyline points="{path}" fill="none" stroke="{c}" stroke-width="2.4" stroke-linejoin="round" {style}/>')
def bins(a):return [sum(a[k+1:k+51])/50 for k in range(0,2000,50)]
def panel(series,top,h,tick):
    global lo,hi
    y=[v for a,_,_ in series for v in a]
    step=max(tick,tick*math.ceil((max(y)-min(y))/(5*tick)))
    lo=math.floor(min(y)/step)*step;hi=math.ceil(max(y)/step)*step
    def yy(v):return top+h*(hi-v)/(hi-lo)
    for i in range(lo,hi+1,step):
        line(102,yy(i),843,yy(i),grid);text(89,yy(i)+5,i,14,muted,'end')
    for k in range(6):text(102+k*148.2,top+h+24,str(k*200),14,muted,'middle')
    for a,c,style in series:curve([(102+741*(i+.5)/40,yy(v)) for i,v in enumerate(a)],c,style)
    text(473,top+h+47,'模拟时间（ps）',15,muted,'middle')
items=[('combo','保序查表',fg,''),('compact','9 次版',muted,'stroke-dasharray="6 4"'),('joint','11 次联合版',fg,'stroke-dasharray="2 3"'),('hybrid','混合版',red,'')]
e={}
for v in ('combo','compact','joint','dual','ratio','hybrid'):
    e[v]=[float(r['total']) for r in rows(f'ns_{v}_101',old if v=='combo' else d)]
for i,(_,name,c,style) in enumerate(items):
    x=30+i*151
    line(x,82,x+28,82,c,2.4,style);text(x+38,88,name,16,c)
text(862,88,'相对各自初值，kJ/mol',15,muted,'end')
panel([(bins([x-e[v][0] for x in e[v]]),c,style)for v,_,c,style in items],120,205,1)
heading(422,'只改势能近似，读数相差多少')
text(30,455,'红线为混合版减有理式，黑线为联合版减原 11 次版。每组的采样坐标与力都相同，单位为 J/mol。',15,muted)
panel([(bins([(a-b)*1000 for a,b in zip(e[j],e[k])]),c,'') for j,k,c in [('joint','dual',fg),('hybrid','ratio',red)]],484,132,1)
text(30,696,'来源为 2026-12-27 的六条能量记录。每点平均 25 ps 的 50 次采样，拟合使用全部 2,001 点。',14,muted)
finish('stability.svg')
