"""Signed 1 ns slopes, with zero shared across all paired initial states."""
from origin_report import read, SEEDS


def plot(root):
    data = [r for r in read(root/'drift_pairs.csv') if r['start_ps']=='0' and r['end_ps']=='1000']
    assert [int(r['seed']) for r in data]==list(SEEDS)
    lines = ['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1040 534" role="img" aria-labelledby="t d">
<title id="t">11 个种子的 1 ns 总能量漂移</title>
<desc id="d">同一列使用完全匹配的初态。圆点是 V10F，方块是 V11。离零线越近，绝对漂移越小。</desc>
<rect width="1040" height="534" fill="#F5F6F9"/>
<g font-family="PingFang SC,Noto Sans CJK SC,sans-serif" font-size="20" fill="#565E72">
<text x="76" y="38">总能量斜率（kJ/(mol·ns)）</text>
<circle cx="739" cy="31" r="6"/><text x="755" y="38">V10F</text>
<rect x="873" y="25" width="12" height="12" fill="#A6473B"/><text x="896" y="38">V11</text>''']
    def ordinate(x):
        return 314-10*x
    for tick in range(-10,21,5):
        y = ordinate(tick)
        stroke = '#565E72' if tick==0 else '#BDC1CD'
        lines.append(f'<text x="58" y="{y+7}" text-anchor="end">{tick}</text>')
        lines.append(f'<path d="M78 {y} H992" stroke="{stroke}" stroke-width="{2 if tick==0 else 1}"/>')
    for i,r in enumerate(data):
        x = 117+83*i
        a,b = float(r['V10F']),float(r['V11'])
        y,z = ordinate(a),ordinate(b)
        lines.append(f'<path d="M{x} {y:.1f}V{z:.1f}" stroke="#BDC1CD" stroke-width="3"/>')
        lines.append(f'<circle cx="{x}" cy="{y:.1f}" r="6"/>')
        lines.append(f'<rect x="{x-6}" y="{z-6:.1f}" width="12" height="12" fill="#A6473B"/>')
        lines.append(f'<rect x="{x-31}" y="{y-33:.1f}" width="62" height="21" fill="#F5F6F9"/>')
        lines.append(f'<rect x="{x-31}" y="{z+10:.1f}" width="62" height="22" fill="#F5F6F9"/>')
        lines.append(f'<text x="{x}" y="{y-15:.1f}" text-anchor="middle">{a:+.1f}</text>')
        lines.append(f'<text x="{x}" y="{z+28:.1f}" text-anchor="middle" fill="#A6473B">{b:+.1f}</text>')
        lines.append(f'<text x="{x}" y="475" text-anchor="middle" fill="#242633">{r["seed"]}</text>')
    lines.append('<text x="532" y="516" text-anchor="middle">初始速度种子</text>')
    return '\n'.join(lines+['</g></svg>',''])
