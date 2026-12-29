"""Paired contrasts with sensitivity intervals calculated in audit.py."""

import sys
from pathlib import Path

from ...v1.panel import read


def draw(source, target):
    rows = {
        (r["axis"], r["temperature_K"], r["metric"]): r
        for r in read(source)
        if r["candidate"] == "G2"
    }
    ink, muted, hair, accent = "#242633", "#565E72", "#BDC1CD", "#A6473B"
    shapes = [
        '<svg viewBox="0 0 1040 415" width="1040" height="415" xmlns="http://www.w3.org/2000/svg" role="img" aria-labelledby="title desc">',
        '<title id="title">相同训练例数下，三组的新接触误差都上升</title>',
        '<desc id="desc">G2 减 G1，左侧逐位波动误差下降，右侧邻近新接触误差上升。点为均值，线为双侧百分之九十五区间。</desc>',
        '<rect width="1040" height="415" fill="#F5F6F9"/>',
        '<style>text{font-family:"PingFang SC","Source Han Sans SC",sans-serif;font-variant-numeric:tabular-nums}.h{font-family:"Songti SC","Source Han Serif SC",serif;font-weight:600}</style>',
    ]

    def text(x, y, t, sz=19, color=ink, anchor="start", head=""):
        shapes.append(
            f'<text x="{x}" y="{y}" font-size="{sz}" text-anchor="{anchor}" fill="{color}" class="{head}">{t}</text>'
        )

    def line(a, y, b, z, color=hair, w=1):
        shapes.append(f'<path d="M {a} {y} L {b} {z}" stroke="{color}" stroke-width="{w}"/>')

    text(30, 45, "三组的波动误差均值下降，新接触误差都上升", 30, head="h")
    text(30, 80, "同例数，G2 减 G1。负值表示误差下降。横线为双侧 95% 区间。", 18, muted)
    line(30, 101, 1010, 101)
    groups = [
        ("family", "320", "新家族", "320 K · 2 域"),
        ("topology", "320", "新拓扑", "320 K · 2 域"),
        ("all", "348", "新温度", "348 K · 4 域"),
    ]
    for j, (axis, temp, name, desc) in enumerate(groups):
        y = 184 + j * 73
        text(30, y, name, 21)
        text(30, y + 25, desc, 16, muted)
    for k, (m, scale, header, ticks) in enumerate(
        [
            ("rmsf_mae_nm", 1000, "逐位波动误差（pm）", [-8, -6, -4, -2, 0, 2]),
            ("near_new_mae", 100, "邻近新接触误差（百分点）", [-0.4, 0, 0.4, 0.8, 1.2, 1.6]),
        ]
    ):

        def pos(val, k=k, ticks=ticks):
            return 191 + k * 427 + 295 * (val - ticks[0]) / (ticks[-1] - ticks[0])

        text(pos(ticks[0]), 137, header, 21, head="h")
        for tick in ticks:
            x = pos(tick)
            line(x, 162, x, 353, muted if tick == 0 else hair, 1.7 if tick == 0 else 1)
            text(x, 378, f"{tick:g}".replace("-", "−"), 16, muted, "middle")
        for j, (axis, temp, _, _) in enumerate(groups):
            y = 191 + j * 73
            r = rows[axis, temp, m]
            v, a, b = [float(r[key]) * scale for key in ["delta", "lo95", "hi95"]]
            tone = accent if v > 0 else ink
            line(pos(a), y, pos(b), y, tone, 3)
            for x in (a, b):
                line(pos(x), y - 6, pos(x), y + 6, tone, 2)
            shapes.append(f'<circle cx="{pos(v)}" cy="{y}" r="6.5" fill="{tone}"/>')
            text(pos(ticks[-1]) + 87, y + 7, f"{v:+.3f}".replace("-", "−"), 19, tone, "end")
    shapes.append("</svg>")
    with target.open("x") as f:
        f.write("\n".join(shapes) + "\n")


if __name__ == "__main__":
    draw(*map(Path, sys.argv[1:]))
