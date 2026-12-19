"""Re-read source cells. Use anonymous row keys in the evaluation and keep locators."""

import csv
import hashlib
import re
import subprocess
import zipfile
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
    data = []
    for n, temperature in [("5855647", 55), ("6995580", 40)]:
        cells = tab(n, 1)
        assert "min" in cells[0][1] and str(temperature) in cells[0][1] and "Tm" in cells[0][2]
        if n == "5855647":
            assert len(cells) == 9 and "180 min" in paragraph(n, 26) and "DSC" in paragraph(n, 28)
        else:
            assert len(cells) == 4 and "first-order kinetics" in paragraph(n, 9)
            assert "bis-ANS" in txt(article(n).find(".//table-wrap/table-wrap-foot"))
        for j, r in enumerate(cells[1:], 2):
            half = num(r[1])
            state = "beyond_window" if n == "5855647" and half > 180 else "primary"
            alt = num(r[2].split("/")[1]) if n == "6995580" else ""
            data.append(
                dict(
                    pmcid="PMC" + n,
                    panel=n + "_" + str(temperature),
                    material=f"T1r{j}",
                    reference=int(j == 2),
                    temperature_c=temperature,
                    tm_method="DSC" if n == "5855647" else "bis-ANS",
                    tm_raw=r[2],
                    tm_c=num(r[2]),
                    alternate_trp_c=alt,
                    half_raw=r[1],
                    half_min=half,
                    status=state,
                    locator=f"Table 1 r{j} c2/c3",
                )
            )

    def add(n, k, temp, method, tm, h, limit, locator, unit="min", flag=False):
        value = num(h) * (60 if unit == "h" else 1)
        status = "beyond_window" if value > limit else ("curve_conflict" if flag else "primary")
        data.append(
            dict(
                pmcid="PMC" + n,
                panel=n + "_" + str(temp),
                material=f"row{k}",
                reference=int(k == 2),
                temperature_c=temp,
                tm_method=method,
                tm_raw=tm,
                tm_c=num(tm),
                alternate_trp_c="",
                half_raw=h,
                half_min=round(value, 8),
                status=status,
                locator=locator,
            )
        )

    n = "10165151"
    times = ["2.78", "4.64", "3.26", "5.53", "28.41"]
    assert all(h in paragraph(n, 31) for h in times)
    assert "22 h" in paragraph(n, 29) and "65 °C" in paragraph(n, 11)
    tbl = tab(n, 2)
    for k, h in zip([2, 10, 11, 12, 13], times, strict=True):
        add(n, k, 65, "DSC", tbl[k - 1][1], h, 22 * 60, f"Table 2 r{k} c2 + body p31", "h")

    def supp(n, extension):
        with (ROOT / "documents.csv").open() as f:
            (src,) = [
                r
                for r in csv.DictReader(f)
                if r["pmcid"] == "PMC" + n and r["filename"].endswith(extension)
            ]
        path = Path(src["local_file"])
        assert hashlib.sha256(path.read_bytes()).hexdigest() == src["sha256"]
        return path

    n = "7811066"
    with zipfile.ZipFile(supp(n, ".docx")) as doc:
        word = ET.fromstring(doc.read("word/document.xml"))
    cells = [
        [txt(c) for c in tr.findall("./{*}tc")]
        for tr in word.findall(".//{*}tbl")[2].findall(".//{*}tr")
    ]
    assert len(cells) == 10 and "240 min" in paragraph(n, 14) and "70 °C" in paragraph(n, 14)
    assert "Tm" in cells[0][1] and "t1/2" in cells[0][2]
    for k, r in enumerate(cells[1:], 2):
        add(n, k, 70, "DSF", r[1], r[2], 240, f"mmc1.docx S3 r{k} c2/c3")
    n = "4720410"
    # Standalone Word 97 table. No macros or embedded files are run.
    path = supp(n, ".doc")
    lines = [
        s.strip()
        for s in subprocess.check_output(["textutil", "-convert", "txt", "-stdout", str(path)])
        .decode()
        .splitlines()
    ]
    idx = next(i for i, t in enumerate(lines) if t.startswith("Table S1."))
    assert "60 °C" in lines[idx] and "t1/2" in lines[idx + 4]
    for k in range(2, 8):
        i = idx + 5 + 4 * (k - 2)
        add(
            n,
            k,
            60,
            "CD",
            lines[i + 1],
            lines[i + 3],
            90,
            f"DOC Table S1 r{k} c2/c4 + Fig 2B",
            flag=True,
        )
    save("thermal.csv", data)
    return data


if __name__ == "__main__":
    thermal()
