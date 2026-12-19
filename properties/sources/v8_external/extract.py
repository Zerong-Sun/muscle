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

    def row(n, k, temp, method, tm, half, locator, unit="min", status="primary", delta=False):
        ref = int(k == 2)
        out.append(
            dict(
                pmcid="PMC" + n,
                panel=n + "_" + str(temp),
                material=f"row{k}",
                reference=ref,
                temperature_c=temp,
                tm_method=method,
                tm_raw=tm,
                tm_c="" if delta else num(tm),
                reported_delta_c=num(tm) if delta else "",
                half_raw=half,
                half_unit=unit,
                half_min=num(half) * (60 if unit == "h" else 1) if half not in ("nm", "") else "",
                status=status,
                locator=locator,
            )
        )

    # 1-based JATS cells. The two temperature panels in the same article reuse the Tm column.
    for n, t, temp, method, tm, h in [
        ("5286519", 2, 60, "intrinsic fluorescence", 4, 5),
        ("7821111", 1, 80, "DSF", 4, 2),
        ("8461973", 2, 60, "DSF", 3, 4),
        ("9986629", 1, 70, "DSC", 8, 7),
        ("11380507", 2, 55, "DSC", 9, 6),
        ("11380507", 2, 80, "DSC", 9, 7),
    ]:
        table = tab(n, t)
        assert "tm" in table[0][tm - 1].lower().replace(" ", "")
        assert "min" in table[0][h - 1]
        for k, r in enumerate(table[1:], 2):
            state = "unmeasured" if r[h - 1] == "nm" else "primary"
            if n == "11380507" and k == 5:
                state = "endpoint_label_conflict"
            row(n, k, temp, method, r[tm - 1], r[h - 1], f"Table {t} r{k} c{tm}/{h}", status=state)
    # Multiple methods on the same material. Use the first method in printed order once.
    n = "11685841"
    data = tab(n, 1)
    assert "58°C" in data[6][0] and "DSF" in data[1][0]
    for j in [1, 2]:
        row(n, j + 1, 58, "DSF", data[1][j], data[6][j], f"Table 1 r2/r7 c{j + 1}")
    # Keep both downward Tm cases with explicitly missing exact times.
    n = "4839689"
    text = paragraph(n, 17)
    assert "59 min to 81.4 min and 81.2 min" in text and "59 min to 87.5 min" in text
    for k, half in enumerate(["59", "", "81.4", "", "81.2", "87.5"], 2):
        row(
            n,
            k,
            60,
            "DSC",
            tab(n, 3)[k - 1][1],
            half,
            f"Table 3 r{k} c2 + body p17 (Fig 1)",
            status="primary" if half else "direction_only",
        )
    n = "12112969"
    assert "38.4 h" in paragraph(n, 13) and "5.5 h" in paragraph(n, 13)
    for k, half in [(2, "5.5"), (13, "38.4")]:
        row(
            n,
            k,
            50,
            "nanoDSF",
            tab(n, 1)[k - 1][1],
            half,
            f"Table 1 r{k} c2 + body p13 (Fig 4c)",
            "h",
        )
    n = "9490058"
    assert "8, 9.73, and 15.58 min" in paragraph(n, 31)
    for k, (tm, half) in enumerate([("50.05", "8"), ("50.40", "9.73"), ("51.31", "15.58")], 2):
        assert tm + "°C" in paragraph(n, 27)
        row(n, k, 50, "thermal shift", tm, half, f"body p27/p31 (Figs 2/4B), ordinal {k - 1}")
    n = "8091735"
    for k, delta in enumerate(["0", "1.8 ± 0.1", "1.3 ± 0.1", "1.6 ± 0.1"], 2):
        assert k == 2 or delta in paragraph(n, 15)
        row(
            n,
            k,
            60,
            "DSC",
            delta,
            tab(n, 1)[k - 1][2],
            f"Table 1 r{k} c3 + body p15 (Fig 3)",
            status="delta_only",
            delta=True,
        )
    return out


def history():
    rows = []
    n = "7132411"
    # Colspan affects both rows. An empty block covers D2, D3, D4.
    table = article(n).findall(".//table-wrap")[2].findall(".//tr")
    days = [int(txt(x)[1:]) for x in table[0][1:]]
    assert days == [0, 1, 2, 3, 4, 7, 14] and "ELISA" in paragraph(n, 29)
    for numrow, temp in [(3, 5), (6, 20)]:
        cells = []
        for j, c in enumerate(table[numrow - 1][1:], 2):
            cells.extend([(j, txt(c))] * int(c.get("colspan", "1")))
        for d, (j, x) in zip(days, cells, strict=True):
            rows.append(
                dict(
                    pmcid="PMC" + n,
                    material="pembrolizumab",
                    series=f"{temp}C",
                    temperature_c=temp,
                    assay="competitive ELISA",
                    time_day=d,
                    value_pct=x,
                    quality="reported" if x else "untested",
                    locator=f"Table 3 r{numrow} c{j} D{d}",
                )
            )
    return rows


if __name__ == "__main__":
    values = thermal()
    assert len({(r["panel"], r["material"]) for r in values}) == len(values)
    save("thermal.csv", values)
    save("binding.csv", history())


def figure():
    """Two values visible as bars only. Outside the direct-value benchmark."""
    n = "4839689"
    loc = Path(ARTICLES[n]["local_file"]).with_name("pone.0154036.g001.jpg")
    sha = hashlib.sha256(loc.read_bytes()).hexdigest()
    assert sha == "a3f9aadd3fa32ecdb5230af6c86fdd27fe1e129a57c868b906a209357ce1c4f4"
    save(
        "figures.csv",
        [
            dict(
                pmcid="PMC" + n,
                figure="Fig 1b",
                local_file=str(loc),
                sha256=sha,
                url="https://pmc-oa-opendata.s3.amazonaws.com/PMC4839689.1/pone.0154036.g001.jpg?md5=b87f3e49af7106de12f78af8cd24cbd0",
            )
        ],
    )
    rows = []
    for k, x, y in [(3, 255, 821), (5, 414, 796)]:
        rows.append(
            dict(
                pmcid="PMC" + n,
                material="row" + str(k),
                locator="Fig 1b bar " + str(k - 1),
                x_px=x,
                y_px=y,
                zero_px=900,
                hundred_px=513,
                half_min=(900 - y) * 100 / 387,
                readout_2px_min=2 * 100 / 387,
            )
        )
    save("thermal_graph.csv", rows)


if __name__ == "__main__":
    figure()
