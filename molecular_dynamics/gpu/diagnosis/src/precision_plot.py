"""Signed drift at matching initial states, 1 ns only."""
from precision_report import read, SEEDS


def plot(root):
    data=[r for r in read(root/'drift_pairs.csv') if r['start_ps']=='0' and r['end_ps']=='1000']
    assert [int(r['seed']) for r in data]==list(SEEDS)
    values=[float(r[k]) for r in data for k in ('V11','V12')]
    top=max(2,int(max(values)+1.8)//2*2+2)
    bottom=min(-10,-(int(-min(values)+1.8)//2*2+2))
    lines=['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 559" role="img" aria-labelledby="t d">
<title id="t">V11 与 V12 的 1 ns 总能量斜率</title>
<desc id="d">横轴为初始速度种子。圆点表示 V11，方块表示 V12。离零线越近，漂移越小。</desc>
<rect width="1200" height="559" fill="#F5F6F9"/>
<g font-family="PingFang SC,Noto Sans CJK SC,sans-serif" font-size="20" fill="#565E72">
<text x="75" y="36">总能量斜率（kJ/(mol·ns)）</text>
<circle cx="931" cy="29" r="6"/><text x="947" y="36">V11</text>
<rect x="1057" y="23" width="12" height="12" fill="#A6473B"/><text x="1080" y="36">V12</text>''']
    def ordinate(x):
        return 80+380*(top-x)/(top-bottom)
    for tick in range(bottom,top+1,2):
        y=ordinate(tick)
        stroke='#565E72' if tick==0 else '#BDC1CD'
        lines.append(f'<text x="55" y="{y+7:.1f}" text-anchor="end">{tick}</text>')
        lines.append(f'<path d="M75 {y:.1f} H1165" stroke="{stroke}" stroke-width="{2 if tick==0 else 1}"/>')
    for i,r in enumerate(data):
        x=110+78*i
        a,b=float(r['V11']),float(r['V12'])
        y,z=ordinate(a),ordinate(b)
        lines.append(f'<path d="M{x} {y:.1f}V{z:.1f}" stroke="#BDC1CD" stroke-width="3"/>')
        lines.append(f'<circle cx="{x}" cy="{y:.1f}" r="6"/>')
        lines.append(f'<rect x="{x-6}" y="{z-6:.1f}" width="12" height="12" fill="#A6473B"/>')
        for val,h,offset,color in [(a,y,28 if a<b else -15,'#565E72'),(b,z,-15 if a<b else 28,'#A6473B')]:
            lines.append(f'<rect x="{x-31}" y="{h+offset-18:.1f}" width="62" height="22" fill="#F5F6F9"/>')
            lines.append(f'<text x="{x}" y="{h+offset:.1f}" text-anchor="middle" fill="{color}">{val:+.2f}</text>')
        lines.append(f'<text x="{x}" y="500" text-anchor="middle" fill="#242633">{r["seed"]}</text>')
    lines.append('<text x="620" y="542" text-anchor="middle">初始速度种子</text>')
    return '\n'.join(lines+['</g></svg>',''])
