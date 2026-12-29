"""Render the archived C3 comparison and waiting tail, with no fitting."""

import csv
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import PercentFormatter  # noqa: E402

SRC = Path(__file__).resolve().parent / "results/2026-12-29/c3-002"
BG, INK, SUB, GRID, RED = "#F5F6F9", "#242633", "#565E72", "#BDC1CD", "#A6473B"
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


def source(name):
    with (SRC / name).open() as f:
        return list(csv.DictReader(f))


def plot(path):
    fig, (ax, tail) = plt.subplots(
        1, 2, figsize=(12.4, 5.5), gridspec_kw={"width_ratios": [1.13, 1]}
    )
    fig.subplots_adjust(left=0.139, right=0.964, wspace=0.30, top=0.702, bottom=0.215)
    fig.text(
        0.027,
        0.91,
        "分段点在观察窗内时，六组联合预测都通过",
        family="Songti SC",
        weight="semibold",
        size=21,
    )
    fig.text(
        0.028,
        0.832,
        "三阱每组 24 次独立重复。窗外反例沿用双阱训练记录，直到时间 15 才改变速率。",
        color=SUB,
    )
    for a in (ax, tail):
        a.set_axisbelow(True)
        a.tick_params(axis="both", length=0, pad=7)
        a.spines[["top", "right"]].set_visible(False)
    title = dict(family="Songti SC", weight="semibold", size=14, loc="left", pad=14)
    ax.set_title("出口与时间联合误差的 95% 同时上界", **title)
    cases = [f"{fam}_{k}" for fam in ("triple", "memory") for k in ("early", "late", "mixed")]
    measures = {
        (r["system"], r["model"]): float(r["upper95"]) * 100
        for r in source("scores.csv")
        if r["metric"] == "cif"
    }
    ax.set_xlim(0, 20.5)
    ax.set_ylim(-0.57, 5.57)
    ax.set_xticks([0, 6, 10, 15, 20])
    ax.set_xlabel("误差上界（百分点）", labelpad=9, color=SUB)
    ax.set_yticks(
        list(range(5, -1, -1)),
        [f"{a} · {b}" for a in ("普通", "带记忆") for b in ("提前", "延后", "分状态")],
    )
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.axvline(6, ls=(0, (3, 3)), color=SUB, lw=1.35)
    for i, case in enumerate(cases):
        learned, f = measures[case, "learned"], measures[case, "fixed"]
        y = 5 - i
        ax.plot([learned, f], [y, y], lw=1.3, color=GRID)
        ax.scatter([learned], [y], s=43, fc=RED, ec=RED, zorder=3)
        ax.scatter([f], [y], s=45, fc=BG, ec=INK, lw=1.4, zorder=3)
        ax.text(learned - 0.54, y, f"{learned:.2f}", va="center", ha="right", color=RED, size=9.5)
        ax.text(f + 0.51, y, f"{f:.2f}", va="center", ha="left", size=9.5)
    tail.set_title("相同训练记录下，双阱仍未退出的比例", **title)
    tail.set(xlim=(8, 24), ylim=(0, 0.45))
    tail.set_xticks([8, 10, 12, 15, 16, 20, 24])
    tail.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
    tail.yaxis.set_major_formatter(PercentFormatter(1))
    tail.set_xlabel("已停留时长（合成时间单位）", labelpad=9, color=SUB)
    tail.grid(axis="y", lw=0.6, color=GRID)
    tail.axvline(10, color=GRID, zorder=1)
    tail.axvline(15, color=GRID, zorder=1)
    tail.text(10.24, 0.414, "训练截止", size=10, color=SUB)
    tail.text(15.24, 0.414, "速率改变", size=10, color=SUB)
    rows = [
        x
        for x in source("survival.csv")
        if x["entry"] == "0"
        and x["model"] == "learned"
        and float(x["time"]) >= 8
        and x["system"] == "outside"
    ]
    # Compute the exact prediction at every plotted point from the released null fits.
    # Both worlds share the same training files and the same pre-gate predictions.
    import json

    import numpy as np

    assigned = json.loads((SRC / "kernel.json").read_text())["systems"]["null"]["trials"]
    r = np.array([x["rates"][0][0][1] for x in assigned])
    t = np.linspace(8, 24, 241)
    tail.plot(t, np.exp(-t[:, None] * r).mean(1), lw=2.1, color=INK)
    t = [float(x["time"]) for x in rows]
    values = [float(x["heldout"]) for x in rows]
    # Use raw event times to display the empirical fall at the true change.
    with np.load(SRC / "holdout/outside.npz") as data:
        times = np.sort(data["wait"][:, :2048].ravel())
    q = np.linspace(8, 24, 241)
    tail.plot(
        q, 1 - np.searchsorted(times, q, side="right") / len(times), color=RED, lw=1.8, ls="--"
    )
    tail.scatter(t, values, s=34, fc=BG, ec=RED, clip_on=False, zorder=5)
    mark = next(row for row in rows if float(row["time"]) == 20)
    for key, color in [("pred", INK), ("heldout", RED)]:
        value = float(mark[key])
        tail.text(20.28, value + 0.022, f"{value:.2%}", color=color, size=10)
    fig.text(0.085, 0.064, "●  自动分段", color=RED)
    fig.text(0.204, 0.064, "○  固定在 2")
    fig.text(0.342, 0.064, "虚线为 6 个百分点上限", color=SUB)
    fig.text(0.598, 0.064, "实线为预测")
    fig.text(0.756, 0.064, "虚线为窗外变化的留出观察", color=RED)
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    plot(sys.argv[1])
