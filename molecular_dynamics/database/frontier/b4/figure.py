"""Visualize q versus the share of first crossings on the same grid."""

import csv
from pathlib import Path

root = Path(__file__).resolve().parent
with (root / "v1/results/2026-12-30/B4-001/reference.csv").open() as f:
    rows = [r for r in csv.DictReader(f) if r["case"] == "twin"]
items = [
    """<svg xmlns="http://www.w3.org/2000/svg" width="1540" height="730" viewBox="0 0 770 365" role="img" aria-labelledby="title desc">
<title id="title">同样的先达概率，对应不同的路径份额</title>
<desc id="desc">对称双通道，截面各格先到 B 的概率均为百分之五十。第负三格和第三格各有约百分之二十一点六的路径通过，中央仅约百分之零点零六。</desc>
<rect width="770" height="365" fill="#F5F6F9"/>
<g font-family="PingFang SC, Noto Sans CJK SC, sans-serif" font-size="14" fill="#565E72">
<text x="28" y="37" font-size="22" font-family="Songti SC, Noto Serif CJK SC, serif" font-weight="600" fill="#242633">同样的先达概率，对应不同的路径份额</text>
<text x="28" y="67">对称双通道模型中，分界面上 13 个格点先到 B 的概率均为 50%。</text>
<text x="28" y="101">首次穿过各格点的路径份额（%）</text>
"""
]
for val in (0, 5, 10, 15, 20):
    y = 285 - val * 7
    items.append(f'<path d="M64 {y}H742" stroke="#BDC1CD" stroke-width=".7"/>')
    items.append(f'<text x="52" y="{y + 5}" text-anchor="end">{val}</text>')
for i, row in enumerate(rows):
    x = 88 + i * 52
    val = float(row["share"]) * 100
    y = 285 - val * 7
    color = "#A6473B" if i in (3, 9) else "#565E72"
    items.append(
        f'<rect x="{x - 13}" y="{y:.3f}" width="26" height="{val * 7:.3f}" fill="{color}"/>'
    )
    items.append(f'<text x="{x}" y="307" text-anchor="middle">{row["y"]}</text>')
    if i in (3, 6, 9):
        items.append(
            f'<text x="{x}" y="{y - 10:.2f}" fill="{color}" text-anchor="middle">{val:.2f}%</text>'
        )
items.append(
    '<text x="403" y="342" text-anchor="middle">首次穿过 x = 0 的格点位置 y</text></g></svg>'
)
(root / "gates.svg").write_text("\n".join(items) + "\n")
