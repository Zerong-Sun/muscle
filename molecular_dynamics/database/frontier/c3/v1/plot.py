"""Rebuild the static C3 waiting-curve file from the released numeric table."""

import csv
import sys
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "results/2026-12-29/c3-001/survival.csv"
BG, INK, SUB, GRID, ACCENT = "#F5F6F9", "#242633", "#565E72", "#BDC1CD", "#A6473B"
mpl.rcParams.update(
    {
        "font.family": ["Heiti TC", "DejaVu Sans"],
        "text.color": INK,
        "axes.facecolor": BG,
        "figure.facecolor": BG,
        "axes.edgecolor": GRID,
        "xtick.color": SUB,
        "ytick.color": SUB,
        "font.size": 11,
        "axes.unicode_minus": False,
    }
)


def plot(target):
    with SOURCE.open() as stream:
        rows = list(csv.DictReader(stream))
    panels = [
        ("double", "0", "双阱", "ctmc", "fast", "指数等待", "两倍速率"),
        ("triple", "0", "三阱", "semi", "ctmc", "分段等待", "指数等待"),
        ("memory", "3", "带记忆三阱", "history", "semi", "分段加历史", "仅分段"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.95), sharey=True)
    fig.subplots_adjust(left=0.069, right=0.973, top=0.692, bottom=0.225, wspace=0.19)
    fig.text(
        0.026,
        0.91,
        "进入状态 0 后，仍未离开的比例",
        fontsize=21,
        family="Songti SC",
        weight="semibold",
    )
    fig.text(0.027, 0.834, "每个入口独立发射 49,152 次，展示前 10 个合成时间单位", color=SUB)
    for ax, (case, entry, title, chosen, alt, first, second) in zip(axes, panels):  # noqa: B905

        def select(model, case=case, entry=entry):
            return [
                row
                for row in rows
                if row["system"] == case
                and row["model"] == model
                and row["entry"] == entry
                and float(row["time"]) <= 10
            ]

        data, other = select(chosen), select(alt)
        assert [x["heldout"] for x in data] == [x["heldout"] for x in other]
        time = np.array([float(x["time"]) for x in data])
        for series, style, color in [(other, (0, (4, 3)), SUB), (data, "-", ACCENT)]:
            y = np.array([float(row["pred"]) for row in series])
            ax.plot(time, y, color=color, lw=2.2, ls=style, clip_on=False)
        val = np.array([float(row["heldout"]) for row in data])
        ax.plot(time, val, ls="none", ms=5.3, marker="o", mfc=BG, mec=INK, mew=1.4, clip_on=False)
        ax.set_xlim(0, 10)
        ax.set_xticks(range(0, 11, 2))
        ax.set_ylim(0, 1)
        ax.set_yticks(np.linspace(0, 1, 5), ["0", "25%", "50%", "75%", "100%"])
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=0.65, color=GRID)
        ax.tick_params(axis="both", length=0, pad=8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_title(title, loc="left", fontsize=15, pad=12, family="Songti SC", weight="semibold")
        for xpos, label, style, color in [
            (0.03, first, "-", ACCENT),
            (0.54, second, (0, (4, 3)), SUB),
        ]:
            ax.plot(
                [xpos, xpos + 0.09],
                [-0.28, -0.28],
                transform=ax.transAxes,
                color=color,
                ls=style,
                lw=2.1,
                clip_on=False,
            )
            ax.text(xpos + 0.115, -0.28, label, color=color, va="center", transform=ax.transAxes)
    fig.text(0.75, 0.834, "○  独立留出观察", color=INK, fontsize=12)
    fig.text(
        0.027, 0.025, "C3    /    2026-12-29     ·     c3-001  /  survival.csv", color=SUB, size=9
    )
    fig.savefig(target, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    plot(sys.argv[1])
