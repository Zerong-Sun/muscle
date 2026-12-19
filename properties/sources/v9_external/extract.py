"""Re-read source cells. Use anonymous row keys in the evaluation and keep locators."""

import csv
import hashlib
import re
from functools import cache
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent
with (ROOT / "documents.csv").open() as fp:
    ARTICLES = {r["pmcid"][3:]: r for r in csv.DictReader(fp) if r["kind"] == "article"}


def save(name, rows):
    with (ROOT / name).open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def txt(n):
    return " ".join("".join(n.itertext()).split())


@cache
def article(n):
    r = ARTICLES[n]
    source = Path(r["local_file"]).read_bytes()
    if hashlib.sha256(source).hexdigest() != r["sha256"]:
        raise ValueError(n)
    return ET.fromstring(source)


def tab(n, i):
    el = article(n).findall(".//table-wrap")[i - 1]
    assert re.sub(r"\D", "", txt(el.find("label"))) == str(i)
    return [[txt(c) for c in tr] for tr in el.findall(".//tr")]


def paragraph(n, i):
    return txt(article(n).findall(".//body//p")[i - 1])


def num(s):
    return float(re.match(r"[0-9.]+", s)[0])


def thermal():
    out = []

    def row(n, k, first, temp, method, tm, half, loc, unit="min", status="primary", note=""):
        out.append(
            dict(
                pmcid="PMC" + n,
                panel=n + "_" + str(temp),
                material=f"row{k}",
                reference=int(k == first),
                temperature_c=temp,
                tm_method=method,
                tm_raw=tm,
                tm_c=num(tm),
                half_raw=half,
                half_unit=unit,
                half_min=round(num(half) * (60 if unit == "h" else 1), 9),
                status=status,
                locator=loc,
                note_zh=note,
            )
        )

    for n, t, first, last, temp, method, ct, ch, note in [
        ("3299623", 4, 2, 11, 60, "DSF", 2, 3, "原单位为小时。正文第 66 段观测至 6 小时。"),
        (
            "5651918",
            1,
            4,
            8,
            55,
            "DSC",
            6,
            4,
            "Tm 在 pH 4.5、半衰期在 pH 4.0 测量。各材料的安排一致。",
        ),
        ("3466181", 3, 3, 8, 78, "DSC", 4, 3, "括号内为倍数。补图 S7 至 40 分钟。"),
        ("5033358", 1, 3, 5, 45, "CD", 7, 5, "见脚注 b 和 d。整构建体读数。"),
        ("6479498", 1, 2, 6, 40, "DSF", 4, 3, "与 PMC8081293 共享亲本。末两行和正文第 8 段不符。"),
        (
            "8081293",
            1,
            2,
            5,
            40,
            "DSF",
            4,
            3,
            "与 PMC6479498 共享亲本。个别误差项与正文或补表有异，不按误差加权。",
        ),
        ("8339078", 2, 2, 9, 60, "DSC", 4, 3, "表题写最适温度，按列名和正文第 19 段识别为 Tm。"),
        ("9399683", 2, 2, 5, 45, "DSF", 5, 6, "采样间隔 20 分钟，参照半衰期短于首个间隔。"),
        (
            "13261307",
            1,
            3,
            7,
            60,
            "Thermofluor_signal_unclear",
            9,
            10,
            "第 41 段同时写有染料和内源荧光。第 43 段给出的观测上限为 120 分钟。",
        ),
        (
            "6148764",
            1,
            2,
            7,
            50,
            "unresolved",
            4,
            3,
            "正文第 14 段与第 38–39 段的 CD 和 DSC 说明不一致。",
        ),
    ]:
        rows = tab(n, t)
        assert len(rows) == last, (n, len(rows))
        assert "tm" in "".join(str(rows[: first - 1]).lower().split()), n
        for k in range(first, last + 1):
            cells = rows[k - 1]
            state = "primary"
            limits = {"3299623": 6, "3466181": 40, "13261307": 120}
            if n == "6479498" and k in (5, 6):
                assert "18.4 min" in paragraph(n, 8)
                state = "text_conflict"
            if n in limits and num(cells[ch - 1]) > limits[n]:
                state = "duration_extrapolated"
            if n == "6148764":
                state = "method_conflict"
            row(
                n,
                k,
                first,
                temp,
                method,
                cells[ct - 1],
                cells[ch - 1],
                f"Table {t} r{k} c{ct}/{ch}",
                "h" if n == "3299623" else "min",
                state,
                note,
            )
    for n, t, temps, tms, method in [
        ("7492553", 2, [20, 30, 40, 50, 60], ["60", "66.0", "62.5", "68"], "DSF"),
        ("4906821", 1, [65, 70, 75, 80], ["50.55", "54.19", "51.14", "52.02", "56.49"], "DSC"),
    ]:
        rows = tab(n, t)
        desc = paragraph(n, 31)
        context = n == "4906821"
        assert all(v in desc for v in tms)
        assert [int(re.search(r"\d+", s)[0]) for s in rows[1] if re.search(r"\d+", s)] == temps
        for col, temp in enumerate(temps, 2):
            for k, tm in enumerate(tms, 3):
                row(
                    n,
                    k,
                    3,
                    temp,
                    method,
                    tm,
                    rows[k - 1][col - 1],
                    f"body p31 + Table {t} r{k} c{col}",
                    status="assay_context" if context else "primary",
                    note="各材料采用各自最适 pH，见正文第 54 段。"
                    if context
                    else "仅用温度系列。同一材料的 Tm 在各温度复用。",
                )
    n = "7568399"
    t1, t2, t3 = (tab(n, i) for i in (1, 2, 3))
    assert "55" in t1[0][4] and "57" in t2[0][2] and "Tm" in t3[0][3]
    assert t1[1][0] == t3[1][0] and t1[3][0].rstrip("c") in t3[2][1]
    for k, j in [(2, 2), (4, 3)]:
        row(
            n,
            j,
            2,
            55,
            "nanoDSF",
            t3[j - 1][3],
            t1[k - 1][4],
            f"Table 1 r{k} c5 + Table 3 r{j} c4",
            note="两表按材料对应。与 57 °C 组共享两项 Tm。",
        )
    for j, k in enumerate([2, 3, 7, 11, 12, 13], 2):
        assert t2[k - 1][0] == t3[j - 1][0]
        row(
            n,
            j,
            2,
            57,
            "nanoDSF",
            t3[j - 1][3],
            t2[k - 1][2],
            f"Table 2 r{k} c3 + Table 3 r{j} c4",
            note="以论文的 M0 为参照。仅保留两表同编号。",
        )
    n = "6627800"
    halves = ["1.90", "0.37", "4.15", "3.06", "0.75", "0.56", "0.41"]
    assert all(h in paragraph(n, 9) for h in halves)
    rows = tab(n, 2)
    for k, h in enumerate(halves, 2):
        row(
            n,
            k,
            2,
            45,
            "DSC",
            rows[k - 1][5],
            h,
            f"Table 2 r{k} c6 + body p9",
            "h",
            "text_conflict" if k == 5 else "assay_context",
            "正文第 10 段与表中 Tm 不符。"
            if k == 5
            else "残活复测条件可能随材料变化。见正文第 9、23–24 段。",
        )
    save("thermal.csv", out)
    return out


if __name__ == "__main__":
    thermal()
