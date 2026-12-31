"""Evidence figure from all 306 generated frames and 18 secondary comparisons."""

import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def plot():
    def rows(name):
        return list(csv.DictReader((HERE / "results" / name).read_text().splitlines()))

    frames = rows("frames.csv")
    extra = rows("sensitivity.csv")
    ink = "#242633"
    muted = "#565E72"
    edge = "#BDC1CD"
    red = "#A6473B"
    bg = "#F5F6F9"
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1800" height="1060" '
        'viewBox="0 0 900 530" role="img" '
        'aria-label="5 ps 双轨最低接触投影及三个参考副本的复验结果">',
        f'<rect width="900" height="530" fill="{bg}"/>',
        '<g font-family="PingFang SC,Noto Sans CJK SC,sans-serif">',
    ]

    def text(x, y, msg, size=14, c=muted, align="start", title=False):
        style = 'font-weight="600" font-family="Songti SC,serif"' if title else ""
        parts.append(
            f'<text x="{x}" y="{y}" font-size="{size}" '
            f'text-anchor="{align}" fill="{c}" {style}>{msg}</text>'
        )

    def line(x1, y1, x2, y2, color=edge, dash="0"):
        parts.append(
            f'<line x1="{x1}" x2="{x2}" y1="{y1}" y2="{y2}" '
            f'stroke-dasharray="{dash}" stroke="{color}"/>'
        )

    text(26, 41, "两条轨迹都保持开放，单个参考副本仍可能给出不同判断", 25, ink, title=True)
    text(26, 77, "编号", 16, ink)
    text(122, 77, "逐帧最低接触投影", 16, ink)
    text(663, 77, "单副本评分 · 最后 1 ps 最低值", 16, ink)
    text(122, 102, "合并三个参考副本，虚线为 0.50 门槛")
    for k in range(3):
        text(692 + 72 * k, 105, "副本 " + str(k + 2), align="middle")

    def xx(k):
        return 122 + 10 * k

    for j, idx in enumerate(["3", "7", "11"]):
        baseline = 211 + 110 * j

        def yy(z, base=baseline):
            return round(base - 75 * z, 3)

        text(39, baseline - 32, idx, 18, ink, align="middle")
        line(122, baseline, 622, baseline)
        line(122, yy(0.5), 622, yy(0.5), red, "4 4")
        line(xx(40), yy(1.17), xx(40), baseline, edge, "2 3")
        for y in [0, 0.5, 1]:
            text(102, yy(y) + 5, f"{y:.1f}", 13, red if y == 0.5 else muted, align="end")
        points = []
        fail = []
        for k in range(51):
            g = [
                r
                for r in frames
                if r["arm"] == "joint" and r["id"] == idx and float(r["time_ps"]) == k / 10
            ]
            assert len(g) == 2
            x = xx(k)
            y = yy(min(float(r["projection"]) for r in g))
            points.append(f"{x},{y}")
            if any(r["state"] != "1" for r in g):
                fail.append(
                    f'<circle cx="{x}" cy="{y}" r="2.7" fill="{bg}" '
                    f'stroke="{red}" stroke-width="1.6"/>'
                )
        parts.append(
            f'<polyline points="{" ".join(points)}" stroke="{ink}" stroke-width="2" '
            f'stroke-linejoin="round" fill="none"/>'
        )
        parts.extend(fail)
        for k in range(3):
            value = min(
                float(x["single_min"])
                for x in extra
                if x["id"] == idx and x["arm"] == "joint" and int(x["reference"]) == k + 2
            )
            text(
                692 + 72 * k,
                baseline - 32,
                f"{value:.3f}",
                16,
                ink if value >= 0.5 else red,
                align="middle",
            )
            text(
                692 + 72 * k,
                baseline - 11,
                "达标" if value >= 0.5 else "未过",
                13,
                muted if value >= 0.5 else red,
                align="middle",
            )
    for k in range(6):
        text(xx(k * 10), 453, str(k), align="middle")
    text(372, 478, "无引导模拟时间（ps）", 15, ink, "middle")
    text(26, 511, "空心点表示至少一条轨迹未保持局部开放。右表为事后逐副本复核，只比较接触投影。")
    return "\n".join([*parts, "</g></svg>", ""])


if __name__ == "__main__":
    if "--check" in sys.argv:
        assert (HERE / "retention.svg").read_text() == plot()
    else:
        (HERE / "retention.svg").write_text(plot())
