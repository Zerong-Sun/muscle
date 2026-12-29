"""Render the frozen run-level flux diagnostics as a self-contained SVG."""

import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent


def make():
    src = HERE / "results/2026-12-30/C2-002/analysis/curves.csv"
    with src.open() as stream:
        data = list(csv.DictReader(stream))
    pieces = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1560"'
        ' height="840" viewBox="0 0 780 420" role="img" aria-labelledby="title desc">',
        '<title id="title">稀有三阱的累计到达通量</title>',
        '<desc id="desc">从预热结束后开始计时。'
        "64 个独立重复的平均通量除以精确通量，分层传播稳定在 1 附近。</desc>",
        '<rect width="780" height="420" fill="#F5F6F9"/>',
        '<g font-family="PingFang SC,Noto Sans CJK SC,sans-serif" fill="#242633" font-size="14">',
        '<text x="28" y="35" font-family="Songti SC,Noto'
        ' Serif CJK SC,serif" font-weight="600" font-size="22">'
        "预热后，累计到达通量如何接近真值</text>",
        '<text x="28" y="63" fill="#565E72">稀有三阱，64 次独立重复平均。'
        "纵轴为累计通量除以精确通量。</text>",
    ]

    def point(x, y):
        return 74 + x * 660 / 8192, 333 - (y - 0.8) * 490

    for j in range(6):
        y = 0.8 + j * 0.1
        _, p = point(0, y)
        pieces.append(
            f'<path d="M74 {p}H734" fill="none" stroke="#BDC1CD"/><text'
            f' x="59" y="{p + 5}" text-anchor="end">{y:.1f}</text>'
        )
    for j in range(5):
        x = j * 2048
        p, _ = point(x, 0)
        pieces.append(f'<text x="{p}" y="356" text-anchor="middle">{x}</text>')
    for i, (name, label, col, dash) in enumerate(
        [
            ("direct", "直接模拟", "#242633", "none"),
            ("pilot4", "每四步分支", "#565E72", "10 5"),
            ("pilot1", "每步分支", "#565E72", "2 3"),
            ("stratified", "每步分层", "#A6473B", "none"),
        ]
    ):
        group = [r for r in data if r["phase"] == "measure" and r["method"] == name]
        coords = [
            point(float(r["ticks"]), float(r["running"]) / float(r["reference"])) for r in group
        ]
        assert all(88 <= y <= 333 for _, y in coords)
        points = " ".join(f"{x:.2f},{y:.2f}" for x, y in coords)
        x = 54 + 155 * i
        pieces.append(
            f'<polyline points="{points}" fill="none" stroke="{col}"'
            f' stroke-width="2" stroke-dasharray="{dash}"/>'
        )
        pieces.append(
            f'<path d="M{x} 393h28" stroke="{col}" stroke-width="2"'
            f' stroke-dasharray="{dash}"/><text x="{x + 36}" y="398">{label}</text>'
        )
    pieces.append('<text x="736" y="398" text-anchor="end">横轴为计分步数</text></g></svg>')
    return "\n".join(pieces) + "\n"


if __name__ == "__main__":
    (HERE / "flux.svg").write_text(make())
