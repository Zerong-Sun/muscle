"""Regenerate the V22 paired-endpoint SVG from archived CSV only."""

import csv
import math
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent


def render():
    with (HERE / "results/analysis/cases.csv").open() as f:
        values = list(csv.DictReader(f))
    data = {
        key: [float(x["delta_end"]) for x in values if x["arm"] == key]
        for key in ["joint", "locked", "heavy_only", "control"]
    }
    ink = "#242633"
    light = "#BDC1CD"
    quiet = "#565E72"
    red = "#A6473B"
    items = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="920" height="474" '
        'viewBox="0 0 920 474" role="img" aria-labelledby="title desc">',
        '<title id="title">各生成方法的末端势能增量</title>',
        '<desc id="desc">上图展示四种方法各十六个端点的原始增能。'
        "下图显示联合旋转比锁定侧链的配对差，十三个为正。</desc>",
        '<rect width="100%" height="100%" fill="#F5F6F9"/>',
        '<g font-family="PingFang SC, Noto Sans CJK SC, sans-serif">',
    ]

    def txt(x, y, s, size=14, color=ink, anchor="start"):
        items.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
            f'fill="{color}">{s}</text>'
        )

    def line(x, y, u, v, color=light):
        items.append(f'<path d="M{x},{y} L{u},{v}" stroke="{color}" fill="none"/>')

    def xpos(x):
        return 210 + 121 * (math.log10(x) - 2)

    txt(25, 32, "未最小化端点相对 A 的势能增量", 20)
    txt(896, 32, "kJ/mol，横轴为对数刻度", 14, quiet, "end")
    for k in range(2, 8):
        x = xpos(10**k)
        line(x, 71, x, 249)
        txt(x, 61, f"{10**k:,}", 12, quiet, "middle")
    txt(896, 61, "中位数", 13, quiet, "end")
    for i, (key, label) in enumerate(
        zip(data, ["联合旋转", "锁定侧链", "锁定且去含氢项", "沿用 V18 损失"], strict=True)
    ):
        y = 93 + 44 * i
        txt(25, y + 5, label, 15)
        for j, value in enumerate(data[key]):
            tone = red if key == "joint" else quiet
            items.append(
                f'<circle cx="{xpos(value):.2f}" cy="{y+7*(j//4-1.5)}" r="3.2" '
                f'fill="{tone}" opacity="0.68"/>'
            )
        txt(896, y + 5, f"{statistics.median(data[key]):,.1f}", 15, ink, "end")
    line(24, 262, 896, 262)
    txt(25, 293, "同编号的势能差，联合旋转减去锁定侧链", 18)
    txt(896, 293, "13 个升高，3 个降低", 14, red, "end")
    for v in [-10, 0, 20, 40]:
        y = 416 - v * 2
        line(75, y, 895, y, quiet if v == 0 else light)
        txt(64, y + 4, str(v), 12, quiet, "end")
    for j, (a, b) in enumerate(zip(data["joint"], data["locked"], strict=True)):
        x = 95 + 52 * j
        diff = a - b
        tone = red if diff > 0 else quiet
        items.append(
            f'<rect x="{x-10}" y="{416-max(0,diff)*2:.2f}" width="20" '
            f'height="{abs(diff)*2:.2f}" fill="{tone}"/>'
        )
        txt(x, 458, str(j), 13, quiet, "middle")
    txt(24, 458, "编号", 12, quiet)
    return "\n".join(items + ["</g></svg>", ""])


if __name__ == "__main__":
    with (HERE / "energy.svg").open("x") as fp:
        fp.write(render())
