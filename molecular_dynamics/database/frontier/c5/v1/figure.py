"""Reproduce the two descriptive panels directly from the sealed score tables."""

import csv
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ONE = HERE / "results/2026-12-29/C5-001"
TWO = HERE / "replication/results/2026-12-29/C5-check-002"
BG, INK, SECONDARY, RULE, RED = "#F5F6F9", "#242633", "#565E72", "#BDC1CD", "#A6473B"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def plot():
    mpl.rcParams.update(
        {
            "font.family": ["Noto Sans CJK SC", "Hiragino Sans GB", "DejaVu Sans"],
            "text.color": INK,
            "axes.facecolor": BG,
            "figure.facecolor": BG,
            "axes.edgecolor": RULE,
            "axes.labelcolor": SECONDARY,
            "xtick.color": SECONDARY,
            "ytick.color": SECONDARY,
            "font.size": 11,
        }
    )
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.6, 4.55))
    fig.subplots_adjust(left=0.067, right=0.98, bottom=0.18, top=0.74, wspace=0.48)
    for pos, heading in [
        (0.043, "同初速下，每对环境有几次判定不同"),
        (0.57, "同一指标随协议改变多少"),
    ]:
        fig.text(pos, 0.905, heading, fontsize=16, weight="semibold", family="Songti SC")
    for ax in (left, right):
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.tick_params(length=0, pad=7)
    left.grid(axis="y", color=RULE, lw=0.6, alpha=0.7)
    first = read(ONE / "blocks.csv")
    groups = [
        [r for r in first if r["group"] == "water"],
        read(TWO / "blocks.csv"),
        [r for r in first if r["group"] == "ion"],
    ]
    for i, data in enumerate(groups):
        label = ["水 24 对", "水复验 48 对", "氯离子 24 对"][i]
        color = [INK, RED, SECONDARY][i]
        counts = np.bincount([min(4, int(r["disagreements"])) for r in data], minlength=5)
        pos = np.arange(5) + (i - 1) * 0.24
        bars = left.bar(pos, 100 * counts / len(data), width=0.205, color=color, label=label)
        left.bar_label(
            bars, labels=[str(n) if n else "" for n in counts], fontsize=10, padding=2, color=color
        )
    left.legend(
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(-0.04, 1),
        ncol=3,
        handlelength=0.8,
        columnspacing=1.1,
        fontsize=10.5,
    )
    left.set_xticks(range(5), ["0", "1", "2", "3", "≥4"])
    left.set_xlabel("每对 12 次发射中的分歧次数", labelpad=9)
    left.set_yticks(range(0, 101, 25), [f"{x}%" for x in range(0, 101, 25)])
    left.set_ylim(0, 102)
    right.grid(axis="x", color=RULE, lw=0.6, alpha=0.7)
    right.axvspan(-10, 10, color=RULE, alpha=0.27)
    right.axvline(0, color=SECONDARY, lw=1)
    right.text(
        0.0,
        1.082,
        "灰带为 ±10 个百分点，线段为同时区间",
        color=SECONDARY,
        fontsize=10.5,
        transform=right.transAxes,
    )
    data = read(ONE / "protocol_bias.csv")
    for j, row in enumerate(data):
        lo, x, hi = [float(row[k]) for k in ("low_pp", "delta_pp", "high_pp")]
        col = RED if row["magnitude"] == "above" else INK
        right.errorbar(
            x, 3 - j, xerr=[[x - lo], [hi - x]], color=col, capsize=4, lw=1.7, fmt="o", ms=6
        )
        right.text(
            x,
            3 - j + 0.19,
            ("0.00" if x == 0 else (f"{x:+.3f}" if x > 0 else f"{x:+.2f}")),
            color=col,
            ha="center",
            va="bottom",
        )
    right.set_yticks([3, 2, 1, 0], [" OBC1 − OBC2", "ILDN − 原力场", "缩短观察期", "隐式 − 显式"])
    right.set_xlim(-73, 42)
    right.set_ylim(-0.45, 3.75)
    right.set_xticks([-60, -40, -20, 0, 20, 40])
    right.set_xlabel("越界率差（百分点）", labelpad=9)
    fig.savefig(HERE / "response.png", dpi=205)
    plt.close(fig)


if __name__ == "__main__":
    plot()
