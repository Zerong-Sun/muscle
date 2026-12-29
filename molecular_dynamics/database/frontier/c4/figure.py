"""Rebuild the report figure from archived CSVs with Matplotlib and Chinese fonts."""

import csv
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
FIRST = HERE / "v1/results/2026-12-29/C4-001/starts.csv"
FINAL = HERE / "v2/results/2026-12-29/C4-004/residuals.csv"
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
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.95))
    fig.subplots_adjust(left=0.075, right=0.98, top=0.83, bottom=0.18, wspace=0.26)
    for ax, title in (
        (a, "同一位置，进入方向改变到达概率"),
        (b, "定向补样降低第 15 格的时间残差"),
    ):
        ax.set_title(title, loc="left", fontsize=16, pad=17, family="Songti SC", weight="semibold")
        ax.spines[["right", "top", "left"]].set_visible(False)
        ax.tick_params(length=0, pad=7)
        ax.grid(axis="y", color=RULE, linewidth=0.6, alpha=0.65)
        ax.set_axisbelow(True)
        ax.set_xlabel("起始格点")
    first = [r for r in read(FIRST) if r["system"] == "persistent"]
    for method, d, label, color, style in [
        ("history", "1", "向右", INK, "-"),
        ("history", "-1", "向左", SECONDARY, "-"),
        ("galerkin", "1", "忽略方向", SECONDARY, "--"),
    ]:
        data = [
            r
            for r in first
            if r["method"] == method and r["direction"] == d and 6 < int(r["index"]) < 18
        ]
        xs = [int(r["index"]) for r in data]
        a.plot(xs, [float(r["q"]) * 100 for r in data], style, color=color, lw=1.7)
        a.text(17.25, float(data[-1]["q"]) * 100, label, fontsize=10, color=color, va="center")
        if method == "history":
            a.scatter(
                xs,
                [float(r["q_shoot"]) * 100 for r in data],
                s=25,
                edgecolors=color,
                facecolors=BG,
                zorder=4,
            )
            center = float(data[5]["q"]) * 100
            a.text(12, center + (7 if d == "1" else -10), f"{center:.1f}%", color=RED, ha="center")
    a.set(xlim=(6.7, 20.3), ylim=(0, 102), xticks=[7, 9, 12, 15, 17])
    a.set_yticks([0, 25, 50, 75, 100], ["0", "25%", "50%", "75%", "100%"])
    final = read(FINAL)
    for arm, label, color, style in [
        ("uniform", "均匀补样", SECONDARY, "--"),
        ("targeted", "定向补样", INK, "-"),
    ]:
        x = list(range(18))
        y = [
            100
            * max(
                abs(float(r["m_scaled"])) for r in final if r["arm"] == arm and int(r["index"]) == j
            )
            for j in x
        ]
        b.plot(x, y, style, color=color, linewidth=1.65, marker="o", ms=3, label=label)
    b.axhline(4, color=RED, lw=1, ls=":")
    b.text(0.2, 4.17, "上限 4%", color=RED, fontsize=10)
    b.set(xlim=(-0.2, 17.3), ylim=(0, 6.1), xticks=[0, 3, 6, 9, 12, 15, 17])
    b.set_yticks([0, 2, 4, 6], ["0", "2%", "4%", "6%"])
    b.legend(frameon=False, loc="upper left", ncol=2, fontsize=10)
    fig.savefig(HERE / "validation.png", dpi=220)


if __name__ == "__main__":
    plot()
