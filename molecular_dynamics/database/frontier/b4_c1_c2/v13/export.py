"""Export sampled configurations and the V13 contact series, without interpolation."""

import argparse
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "examples"
RUN = "results/2026-12-30"


def models(template, coordinates, note):
    lines = [
        line for line in template.read_text().splitlines() if line.startswith(("ATOM  ", "HETATM"))
    ]
    records = [
        "REMARK   1 " + note,
        "REMARK   2 INDEPENDENT IMAGES. NO TIME AXIS OR KINETIC WEIGHT.",
    ]
    for i, xyz in enumerate(coordinates, 1):
        x = xyz * 10
        assert x.shape == (len(lines), 3) and np.isfinite(x).all()
        records.append(f"MODEL     {i:4d}")
        for row, v in zip(lines, x, strict=True):
            records.append((row[:30] + "".join(f"{num:8.3f}" for num in v) + row[54:]).rstrip())
        records.append("ENDMDL")
    return "\n".join(records + ["END", ""])


def chart():
    with (HERE / RUN / "analysis/frames.csv").open() as f:
        data = list(csv.DictReader(f))
    body = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="596" viewBox="0 0 1080 596">',
        "<title>条件生成构象在 5 ps 内的闭合接触保留率</title>",
        '<rect width="1080" height="596" fill="#F5F6F9"/>',
        '<g font-family="PingFang SC, Noto Sans CJK SC, sans-serif" fill="#242633">',
    ]

    def text(x, y, label, size=18, extra=""):
        body.append(f'<text x="{x}" y="{y}" font-size="{size}" {extra}>{label}</text>')

    text(
        52,
        55,
        "条件生成的闭合接触在短程 MD 中逐渐流失",
        34,
        'font-family="Songti SC, Noto Serif CJK SC, serif" font-weight="600"',
    )
    text(
        52, 96, "腺苷酸激酶  ·  27 对闭合接触的恢复率  ·  三次独立赋速的均值", 20, 'fill="#565E72"'
    )

    def x(t):
        return 100 + 180 * t

    def y(value):
        return 465 - 420 * value

    for pct in (0, 20, 40, 60, 80):
        h = y(pct / 100)
        body.append(f'<path d="M100,{h}H1000" fill="none" stroke="#BDC1CD"/>')
        text(84, h + 6, str(pct) + "%", 17, 'text-anchor="end" fill="#565E72"')
    for t in range(6):
        text(x(t), 496, str(t), 17, 'text-anchor="middle"')
    text(550, 528, "模拟时间（ps）", 17, 'text-anchor="middle"')
    for arm, label, color, dash, legend in [
        ("conditional", "有闭合距离信息", "#A6473B", "none", 101),
        ("open", "只给开放态", "#242633", "11 6", 342),
        ("direct", "直接模拟", "#565E72", "4 7", 545),
    ]:
        traces = np.array(
            [
                [
                    float(row["contact"])
                    for row in data
                    if row["arm"] == arm and int(row["rep"]) == j
                ]
                for j in range(3)
            ]
        )
        assert traces.shape == (3, 50)
        pts = " ".join(f"{x((i+1)/10):.1f},{y(v):.2f}" for i, v in enumerate(traces.mean(0)))
        style = f'stroke="{color}" stroke-width="3.5" stroke-dasharray="{dash}" fill="none"'
        body.append(f'<polyline points="{pts}" {style}/><path d="M{legend},566h46" {style}/>')
        text(legend + 58, 572, label, 17)
    h = y(0.4)
    body.append(
        f'<path d="M100,{h}H1000" fill="none" stroke="#565E72" stroke-dasharray="2 5" stroke-width="1.7"/>'
    )
    text(991, h - 12, "单帧接触门槛 40%", 17, 'text-anchor="end" fill="#565E72"')
    text(1000, 572, "来源  V13 / frames.csv", 15, 'text-anchor="end" fill="#565E72"')
    return "\n".join(body + ["</g></svg>", ""])


def exports():
    adk = ROOT / "v6" / RUN / "AdK-006"
    condition = ROOT / "v10" / RUN / "conditional"
    with np.load(adk / "initial.npz") as d:
        states = [d["x"]]
    for number in range(3):
        with np.load(condition / f"jump-{number:02d}.npz") as d:
            states.append(d["final"])
    yield (
        "adk-conditioned.pdb",
        models(
            adk / "initial.pdb", states, "V10 ADK. OPEN START AND PATH 3 NODES 5 11 16. REPLICA 0."
        ),
    )
    with np.load(ROOT / "v9" / RUN / "V9/path1.npz") as d:
        yield (
            "1kwgA03-path1.pdb",
            models(
                ROOT.parent / "internal/data/1kwgA03.pdb",
                d["xyz"][:, 0, -1],
                "V9 1KWGA03. PATH 1. FIVE NODES AFTER MD. REPLICA 0.",
            ),
        )
    yield "contacts.svg", chart()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    if not args.check:
        OUT.mkdir()
    for name, contents in exports():
        if args.check:
            assert (OUT / name).read_text() == contents
        else:
            (OUT / name).write_text(contents)
