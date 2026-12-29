"""Plot paired validation errors and explicitly indicate declined requests."""

import csv
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

DIR = Path(__file__).resolve().parent / "results/2026-12-29"
BASE, FG, MUTED, LINE, RED = "#F5F6F9", "#242633", "#565E72", "#BDC1CD", "#A6473B"
mpl.rcParams.update(
    {
        "font.family": ["Heiti TC", "DejaVu Sans"],
        "text.color": FG,
        "font.size": 11,
        "axes.unicode_minus": False,
        "axes.facecolor": BASE,
        "axes.edgecolor": LINE,
        "figure.facecolor": BASE,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
    }
)


def load(name):
    with (DIR / name).open() as f:
        return list(csv.DictReader(f))


def plot(output):
    t = load("dose-003/test/trials.csv")
    s = load("dose-003/test/scores.csv")
    a = load("evidence-003/paired/ages.csv")
    groups = ["memory_weak/n1536", "memory_weak/n6144"]
    f, (left, right) = plt.subplots(1, 2, figsize=(12.4, 5.7), gridspec_kw={"width_ratios": [1, 1]})
    f.subplots_adjust(left=0.076, right=0.96, wspace=0.33, bottom=0.22, top=0.69)
    f.text(
        0.028,
        0.9,
        "增加训练记录后，弱变化组恢复计时",
        family="Songti SC",
        weight="semibold",
        size=21,
    )
    f.text(
        0.029,
        0.824,
        "带记忆三阱的 24 次配对复验。每入口训练记录从 1,536 条增至 6,144 条，其余条件保持一致。",
        color=MUTED,
    )
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.tick_params(length=0, pad=8)
    style = dict(family="Songti SC", weight="semibold", loc="left", pad=15, size=15)
    left.set_title("出口与等待的相关系数误差", **style)
    data = np.array([[float(r["corr"]) for r in t if r["group"] == g] for g in groups])
    scores = [next(r for r in s if r["group"] == g and r["metric"] == "corr") for g in groups]
    left.set(xlim=(-0.48, 1.55), ylim=(0, 0.22))
    left.set_xticks([0, 1], ["1,536 条", "6,144 条"])
    left.set_yticks([0, 0.06, 0.12, 0.18], ["0", "0.06", "0.12", "0.18"])
    left.grid(axis="y", color=LINE, lw=0.65)
    left.axhline(float(scores[0]["limit"]), lw=1.05, ls="--", color=FG)
    left.text(1.48, 0.126, "上限", color=FG, ha="right", size=10)
    left.plot([0, 1], data, lw=0.9, color=LINE)
    for j, score in enumerate(scores):
        left.scatter(
            np.full(data.shape[1], j),
            data[j],
            s=19,
            facecolors=BASE,
            edgecolors=MUTED,
            lw=0.9,
            zorder=3,
        )
        bound = float(score["upper95"])
        left.scatter([j], [bound], s=65, marker="D", color=RED, zorder=4)
        left.text(
            j + (0.09 if j else -0.09),
            bound,
            f"{bound:.4f}",
            color=RED,
            ha="left" if j else "right",
            va="center",
            size=12,
            weight="semibold",
        )
    right.set_title("6,144 条时，哪些入口可以继续计时", **style)
    right.set(xlim=(0, 100), ylim=(-0.50, 2.60))
    right.set_xticks([0, 25, 50, 75, 100], ["0", "25%", "50%", "75%", "100%"])
    records = [r for r in a if r["group"] == groups[1]]
    right.set_yticks([2, 1, 0], [f"已停留 {r['age']}" for r in records])
    right.grid(axis="x", color=LINE, lw=0.65)
    for j, r in enumerate(records):
        n, total = int(r["released"]), int(r["total"])
        right.barh(2 - j, 100, height=0.34, color=LINE)
        right.barh(2 - j, 100 * n / total, height=0.34, color=MUTED)
        right.text(3, 2 - j, f"{n} / {total}", va="center", color=BASE, weight="bold", size=12)
        right.text(99, 2.28 - j, f"{n / total:.1%} 通过", ha="right", color=FG, size=11)
    f.text(0.075, 0.055, "灰线连接同一次复验", color=MUTED)
    f.text(0.278, 0.055, "◆  单侧 95% 同时上界", color=RED)
    f.text(0.57, 0.055, "深色为允许续推，浅色为拒答。时长为合成单位。", color=MUTED)
    f.savefig(output, dpi=180)
    plt.close(f)


if __name__ == "__main__":
    plot(sys.argv[1])
