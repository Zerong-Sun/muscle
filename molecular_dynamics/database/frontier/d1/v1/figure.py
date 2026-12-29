"""Render the Markdown figure from the frozen, group-balanced learning curve."""

import sys
from pathlib import Path

from .panel import HERE, read

SOURCE = HERE / "runs/2026-12-29-D1-001/results/learning_curve.csv"
INK, MUTED, GRID, ACCENT, BG = "#242633", "#565E72", "#BDC1CD", "#A6473B", "#F5F6F9"


def figure():
    data = {(r["metric"], r["label"]): float(r["error"]) for r in read(SOURCE)}
    svg = [
        '<svg viewBox="0 0 768 355" width="768" height="355" xmlns="http://www.w3.org/2000/svg"',
        ' role="img" aria-labelledby="title desc">',
        '<title id="title">每域增加训练分支后，两项留出误差的变化</title>',
        '<desc id="desc">第二批改用校正候选后，波动误差下降，新接触误差上升。</desc>',
        f'<rect width="768" height="355" fill="{BG}"/>',
        '<g font-family="PingFang SC, Noto Sans CJK SC, sans-serif" font-size="15">',
    ]

    def text(x, y, value, color=MUTED, anchor="middle", size=15):
        svg.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
            f'fill="{color}">{value}</text>'
        )

    def line(x, y, u, v, color=GRID, dash="", w=1):
        opt = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="M{x},{y} L{u},{v}" stroke="{color}" stroke-width="{w}"{opt}/>')

    for left, key, title, ticks, scale in [
        (62, "rmsf_mae_nm", "逐位波动误差（nm）", [0, 0.02, 0.04, 0.06, 0.08], 1),
        (450, "near_new_mae", "近邻新接触误差（百分点）", [10, 10.2, 10.4, 10.6, 10.8], 100),
    ]:

        def y(v, ticks=ticks):
            return round(266 - 194 * (v - ticks[0]) / (ticks[-1] - ticks[0]), 2)

        text(left + 107, 36, title, INK, size=19)
        for t in ticks:
            text(left - 14, y(t) + 5, f"{t:.2f}" if scale == 1 else f"{t:.1f}", anchor="end")
            line(left, y(t), left + 226, y(t))
        line(left, 72, left, 266, MUTED)
        for i in range(3):
            text(left + 111 * i, 293, i * 4)
        a, b, c, d = [y(data[key, k] * scale) for k in ("G0", "G1-first", "G1", "G2")]
        line(left, a, left + 111, b, INK, w=2.5)
        line(left + 111, b, left + 222, c, INK, w=2.5)
        line(left + 111, b, left + 222, d, ACCENT, "6 4", 2.5)
        for i, height in enumerate((a, b, c)):
            svg.append(f'<circle cx="{left + 111 * i}" cy="{height}" r="3.7" fill="{INK}"/>')
        svg.append(f'<rect x="{left + 218}" y="{d - 4}" width="8" height="8" fill="{ACCENT}"/>')
        for group, height, offset, color in [
            ("G1", c, -9 if c < d else 19, INK),
            ("G2", d, -9 if d < c else 19, ACCENT),
        ]:
            label = (
                f"{data[key, group] * scale:.4f}"
                if scale == 1
                else f"{data[key, group] * scale:.2f}"
            )
            text(left + 234, height + offset, group + "  " + label, color, "start")
    text(
        384,
        332,
        "每个训练域新增的分支数　·　G1 续加常规短轨迹，G2 第二批改用校正候选",
        INK,
        size=16,
    )
    return "\n".join([*svg, "</g></svg>", ""])


if __name__ == "__main__":
    with Path(sys.argv[1]).open("x") as f:
        f.write(figure())
