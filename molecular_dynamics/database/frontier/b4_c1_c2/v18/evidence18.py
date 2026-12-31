"""Plot both bottlenecks for all eight paired repeats, directly from the archive."""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def svg():
    root = HERE / "results"
    with np.load(root / "deep.npz") as f:
        x = f["paths"]
        ids = f["ids"]
    m = (
        np.linalg.norm(x[:, -3:, [24, 25, 27]] - x[:, -3:, 50:51], axis=-1)
        .reshape(-1, 2, 3, 3)
        .min((1, 2, 3))
    )
    rows = list(csv.DictReader((root / "score-deep.csv").read_text().splitlines()))
    elements = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1800" height="960" '
        'viewBox="0 0 900 480" role="img" '
        'aria-label="八个入选候选中两个保持局部开放，全部未达到去引导接触的门槛">',
        '<rect width="900" height="480" fill="#F5F6F9"/>',
        '<g font-family="PingFang SC,Noto Sans CJK SC,sans-serif" fill="#242633" font-size="16">',
    ]

    def text(x, y, s, attrs=""):
        elements.append(f'<text x="{x}" y="{y}" {attrs}>{s}</text>')

    def line(x, y, x2, y2, color="#BDC1CD", width=1):
        elements.append(
            f'<line x1="{x}" y1="{y}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}"/>'
        )

    text(
        25,
        38,
        "局部打开后，其余接触仍未达到开放门槛",
        'font-family="Songti SC,serif" font-size="24" font-weight="600"',
    )
    text(25, 80, "编号")
    text(112, 80, "三对距离最小值（nm）")
    text(500, 80, "去掉引导接触后的投影（无量纲）")

    def left(x):
        return 115 + (x - 0.55) * 540

    def right(x):
        return 500 + (x + 0.35) * 340

    for j, (i, d, row) in enumerate(zip(ids, m, rows, strict=True)):
        assert i == int(row["id"]) and int(row["local"]) == (d >= 0.83)
        y = 123 + 37 * j
        v = float(row["min_1155"])
        color = "#A6473B" if d >= 0.83 else "#565E72"
        text(34, y + 6, str(i))
        line(115, y, left(1.05), y)
        line(500, y, right(0.55), y)
        for p, value, ink in [(left(d), d, color), (right(v), v, "#565E72")]:
            elements.append(f'<circle cx="{p}" cy="{y}" r="5" fill="{ink}"/>')
            text(401 if p < 450 else 829, y + 5, f"{value:.3f}", f'font-size="14" fill="{ink}"')
    for p, s in [(left(0.83), "门槛 0.83"), (right(0.50), "门槛 0.50")]:
        line(p, 97, p, 405, "#A6473B", 1.5)
        text(p, 425, s, 'fill="#A6473B" font-size="14" text-anchor="middle"')
    line(right(0), 97, right(0), 405, "#565E72")
    text(right(0), 425, "0", 'fill="#565E72" font-size="14" text-anchor="middle"')
    text(
        25,
        461,
        "每点取两次独立初速各自最后三帧中的最小值。两列都要达到门槛。",
        'fill="#565E72" font-size="14"',
    )
    return "\n".join([*elements, "</g></svg>", ""])


if __name__ == "__main__":
    if "--check" in sys.argv:
        assert (HERE / "evidence.svg").read_text() == svg()
    else:
        (HERE / "evidence.svg").write_text(svg())
