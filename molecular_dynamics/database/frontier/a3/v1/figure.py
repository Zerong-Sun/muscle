"""Render the frozen A3 paired errors and identification intervals as a static SVG."""

import argparse
import csv
from html import escape
from pathlib import Path

RUN = Path(__file__).parent / "results/2026-12-29/run-01"


def load(name):
    with (RUN / name).open() as f:
        return [r for r in csv.DictReader(f) if r["r0_nm"] == "5.0"]


def render():
    rows = load("observables.csv")
    limits = {
        r["id"]: r
        for r in load("bounds.csv")
        if r["support"] == "expanded" and r["channels"] == "joint" and r["band_scale"] == "1.0"
    }
    bg, body, gray, rule, accent = ("#F5F6F9", "#242633", "#565E72", "#BDC1CD", "#A6473B")
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1800" height="1600" '
        'viewBox="0 0 900 800" role="img" aria-labelledby="title desc">',
        '<title id="title">拟合散射后，三处荧光误差变大，八处仍允许短距离占比过半</title>',
        '<desc id="desc">左侧为指导生成减无约束生成的误差。右侧为两种观测约束下的可行区间。'
        "15 个区间均允许占比为零。</desc>",
        f'<rect width="900" height="800" fill="{bg}"/>',
        '<g font-family="PingFang SC, Noto Sans CJK SC, sans-serif">',
    ]

    def label(x, y, s, size=16, color=body, anchor="start", heading=False):
        style = (
            ' font-family="Songti SC, Noto Serif CJK SC, serif" font-weight="600"'
            if heading
            else ""
        )
        lines.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{color}" '
            f'font-size="{size}"{style}>{escape(s)}</text>'
        )

    def line(x, y, x2, y2, color=rule, width=1):
        lines.append(
            f'<path d="M{x:.2f} {y:.2f}L{x2:.2f} {y2:.2f}" stroke="{color}" '
            f'stroke-width="{width}"/>'
        )

    label(30, 48, "散射拟合更好，仍有三处荧光预测变差", 31, heading=True)
    label(30, 80, "每行对应一个配对观测。D 为 6 M 尿素，N 为天然缓冲液。两组编号不配对。", 17, gray)
    line(30, 101, 867, 101)
    label(30, 136, "编号")
    label(106, 136, "荧光绝对误差变化（无量纲）", 18, heading=True)
    label(510, 136, "短距离占比的可行范围（%）", 18, heading=True)
    for v in [-0.4, -0.2, 0, 0.2]:
        x = 319 + 423 * v
        label(x, 169, f"{v:g}", 14, gray, "middle")
        line(x, 182, x, 695, gray if v == 0 else rule)
    for v in [0, 25, 50, 75, 100]:
        x = 510 + 2.75 * v
        label(x, 169, str(v), 14, gray, "middle")
        line(x, 182, x, 695, gray if v == 50 else rule)
    for i, (name, b) in enumerate(limits.items()):
        y = 199 + 33 * i + (18 if i >= 8 else 0)
        pair = {r["method"]: r for r in rows if r["id"] == name}
        delta = float(pair["guided"]["holdout_ae"]) - float(pair["prior"]["holdout_ae"])
        color = accent if pair["guided"]["stop_case"] == "True" else gray
        label(30, y + 5, name, 16, color)
        line(319, y, 319 + 423 * delta, y, color, 7)
        label(479, y + 5, f"{delta:+.3f}" if delta else "0.000", 15, color, "end")
        lo, hi = float(b["lower"]), float(b["upper"])
        line(510 + 275 * lo, y, 510 + 275 * hi, y, body, 6)
        label(866, y + 5, f"{100 * lo:g}–{100 * hi:.1f}", 15, body, "end")
    line(30, 455, 867, 455)
    line(30, 704, 867, 704)
    label(30, 734, "左图为指导组减无约束组，正值表示误差上升。右图以端距不超过 2 nm 为短距离。", 16)
    label(
        30,
        761,
        "来源  Fuertes 等（2017）图 2I 与 A3 回放。假定标尺 5 nm，采用扩展帧库，区间不代表置信度。",
        14,
        gray,
    )
    return "\n".join([*lines, "</g>", "</svg>", ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    path = RUN / "comparison.svg"
    if parser.parse_args().check:
        if path.read_text() != render():
            raise ValueError("Stale plot")
    else:
        with path.open("x") as out:
            out.write(render())
