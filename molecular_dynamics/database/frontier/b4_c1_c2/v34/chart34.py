"""Plot the first irreducible pair gap in each combined pool."""

import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent


def render():
    with (HERE / "results/analysis/missing.csv").open() as f:
        rows = list(csv.DictReader(f))
    first = {}
    for r in rows:
        if r["pool"] == "combined" and r["item"].startswith("C"):
            first.setdefault(r["domain"], r)
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="900" height="404" '
        'viewBox="0 0 900 404" role="img" aria-labelledby="t d">',
        '<title id="t">三种蛋白中最大单对接触缺口</title>',
        '<desc id="d">前两种的全部候选都保持接触，第三种全部不接触。' "留出副本间也有分歧。</desc>",
        '<rect width="900" height="404" fill="#F5F6F9"/>',
        '<g font-family="PingFang SC, Noto Sans CJK SC, sans-serif">',
    ]
    red = "#A6473B"
    ink = "#242633"
    quiet = "#565E72"

    def label(x, y, s, px=14, c=ink, a="start"):
        parts.append(
            f'<text x="{x}" y="{y}" fill="{c}" font-size="{px}" ' f'text-anchor="{a}">{s}</text>'
        )

    def line(x, y, u, v, color="#BDC1CD", width=1):
        parts.append(
            f'<path d="M{x},{y} L{u},{v}" fill="none" stroke="{color}" ' f'stroke-width="{width}"/>'
        )

    def pos(x):
        return 188 + 637 * float(x)

    label(23, 35, "主池无法补足的接触频率", 21)
    label(
        23,
        62,
        "三个圆点从上到下代表副本 2、3、4。黑线为均值，红方块为主池全部 160 帧的值。",
        15,
        quiet,
    )
    for i in range(6):
        x = pos(i / 5)
        label(x, 98, f"{20*i}%", 13, quiet, "middle")
        line(x, 108, x, 377)
    for i, (domain, r) in enumerate(first.items()):
        assert r["pool_low"] == r["pool_high"]
        y = 148 + 94 * i
        label(23, y - 9, domain, 17)
        label(23, y + 15, r["item"][1:].replace("-", "–") + " 接触", 15, quiet)
        z = pos(r["pool_low"])
        mean = pos(r["mean"])
        line(mean, y, z, y, red, 2)
        line(mean, y - 29, mean, y + 29, ink, 2.5)
        parts.append(f'<rect x="{z-6}" y="{y-6}" width="12" height="12" fill="{red}"/>')
        for j in (2, 3, 4):
            x = pos(r[f"rep{j}"])
            parts.append(f'<circle cx="{x}" cy="{y+(j-3)*20}" r="5" fill="{quiet}"/>')
        label(
            (mean + z) / 2, y - 10, f"缺口 {float(r['lower'])*100:.1f} 个百分点", 14, red, "middle"
        )
    return "\n".join(parts + ["</g></svg>", ""])


if __name__ == "__main__":
    with (HERE / "contacts.svg").open("x") as f:
        f.write(render())
