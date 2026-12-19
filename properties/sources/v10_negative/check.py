"""Audit anonymous reported half-lives. Keep every slot and never impute missing values."""

import csv
import hashlib
import io
import re
from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
HOME = HERE.parents[2]
PAIRED = {"7568399", "7045587", "7435748", "8867573"}
LIMIT = {"3448673": 30, "8753991": 60, "5855647": 180, "10782431": 480, "5376179": 72 * 60}


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def text(e):
    return " ".join("".join(e.itertext()).split())


@cache
def article(n):
    for name in ["v6_literature", "v8_external", "v9_external", "v10_external"]:
        folder = HERE.parent / name
        if not any(
            p["pmcid"] == "PMC" + n and p["partition"] == "open"
            for p in read(folder / "papers.csv")
        ):
            continue
        (r,) = [
            d
            for d in read(folder / "documents.csv")
            if d["pmcid"] == "PMC" + n and d["kind"] == "article"
        ]
        assert r["status"] == "verified" and "/open/" in r["local_file"]
        data = (HOME / r["local_file"]).read_bytes()
        assert hashlib.sha256(data).hexdigest() == r["sha256"]
        return ET.fromstring(data)
    raise ValueError(n)


@cache
def table(n, i):
    el = article(n).findall(".//table-wrap")[i - 1]
    label = el.find("label")
    if label is not None:
        assert str(i) in text(label)
    return [[text(c) for c in row] for row in el.findall(".//tr")]


def source():
    out = []

    def cell(
        n,
        t,
        r,
        c,
        temp,
        ref,
        u="min",
        group="main",
        qual="reported",
        tm="not_matched",
        raw=None,
        key=None,
    ):
        if raw is None:
            raw = table(n, t)[r - 1][c - 1]
        match = re.match(r"[<>]?\s*([\d.]+)", raw)
        v = round(float(match[1]) * (60 if u == "h" else 1), 8) if match else None
        assert v or raw in ("", "ND")
        if raw.startswith(("<", ">")):
            qual = "censored"
        elif not v:
            qual = "missing"
        elif n in LIMIT and v > LIMIT[n]:
            qual = "beyond_window"
        out.append(
            dict(
                pmcid="PMC" + n,
                panel=f"{n}_{temp}_{group}",
                material=key or f"T{t}r{r}",
                reference=int(ref),
                temperature_c=temp,
                half_raw=raw,
                half_unit=u,
                half_min=v if v and qual != "censored" else "",
                status=qual,
                locator=f"Table {t} r{r} c{c}",
                tm_status=tm,
            )
        )

    for n, t, start, last, col, temp, unit in [
        ("5376179", 2, 2, 6, 4, 65, "h"),
        ("3448673", 1, 2, 5, 4, 50, "min"),
        ("6940790", 1, 2, 13, 3, 60, "min"),
        ("10782431", 1, 2, 10, 2, 50, "h"),
        ("7568399", 1, 2, 23, 5, 55, "min"),
        ("7568399", 2, 2, 13, 3, 57, "min"),
        ("5855647", 1, 2, 9, 2, 55, "min"),
        ("6995580", 1, 2, 4, 2, 40, "min"),
    ]:
        assert len(table(n, t)) == last
        for r in range(start, last + 1):
            match = (
                n in ("5855647", "6995580")
                or n == "7568399"
                and r in ({2, 4} if t == 1 else {2, 3, 7, 11, 12, 13})
            )
            cell(
                n,
                t,
                r,
                col,
                temp,
                r == start,
                unit,
                qual="historical" if n == "10782431" and r == 2 else "reported",
                tm="matched" if match else "not_matched",
            )
    for col, group in [(2, "buffer"), (3, "mixture")]:
        for r in range(2, 8):
            cell("8753991", 2, r, col, 70, r == 2, group=group)
    for col, temp in enumerate([80, 70, 60], 2):
        for r in range(2, 6):
            cell(
                "8867573",
                1,
                r,
                col,
                temp,
                r == 2,
                "h",
                qual="assay_context" if r == 5 else "reported",
            )
    for col, temp in enumerate([60, 70, 80], 1):
        cell("7435748", 5, 3, col, temp, True, qual="historical", tm="historical")
        for r in range(3, 8):
            cell("7435748", 1, r, col + 1, temp, False, tm="historical")
    for col, temp in enumerate([80, 90, 100], 3):
        for r in (3, 9, 15):
            cell("3777949", 3, r, col, temp, r == 3, "h", qual="state_change")
    for first, group in [(3, "A"), (10, "B")]:
        for r in range(first, first + 7):
            for col, temp in enumerate([80, 90], 2):
                cell(
                    "7045587",
                    3,
                    r,
                    col + int(r == first),
                    temp,
                    r == first,
                    group=group,
                    qual="threshold",
                    key=f"m{r - first}",
                )
    for c in range(2, 6):
        cell("3964248", 1, 5, c, 60, c == 2, "h" if c == 3 else "min", key=f"c{c}")
    for r in (2, 3, 4):
        cell("4103834", 1, r, 7, 45, r == 3, qual="historical" if r == 2 else "reported")
    assert table("10956057", 6)[1][4] == "18/9 min (80 °C)"
    for j, v in enumerate(["18", "9"]):
        cell("10956057", 6, 2, 5, 80, j == 0, qual="host_change", raw=v, key="part" + str(j + 1))
    for r in range(2, 8):
        cell("6148764", 1, r, 3, 50, r == 2, tm="method_conflict")
    for r in range(2, 9):
        prior = [v for v in table("6148764", 1)[1:] if v[0] == table("6148764", 4)[r - 1][0]]
        if prior:
            assert prior[0][2] == table("6148764", 4)[r - 1][2]
            continue
        cell("6148764", 4, r, 3, 50, False)
    return out


def grouped(rows, col):
    by = defaultdict(list)
    for r in rows:
        by[r[col]].append(r)
    return by


def compare(rows):
    out = []
    for panel, group in grouped(rows, "panel").items():
        (ref,) = [r for r in group if r["reference"]]
        for r in group:
            if r is ref:
                continue
            n = r["pmcid"][3:]
            x, y = ref["half_min"], r["half_min"]
            quality = {ref["status"], r["status"]}
            state = next(
                q
                for q in [
                    "missing",
                    "censored",
                    "historical",
                    "beyond_window",
                    "assay_context",
                    "threshold",
                    "state_change",
                    "host_change",
                    "reported",
                ]
                if q in quality
            )
            ratio = y / x if x and y else ""
            sign = ("shorter" if y < x else "longer" if y > x else "equal") if ratio else "unknown"
            bound = ""
            if state == "censored" and x:
                b = float(re.search(r"[\d.]+", r["half_raw"])[0])
                if r["half_raw"].startswith("<") and b <= x:
                    bound = "shorter"
                if r["half_raw"].startswith(">") and b >= x:
                    bound = "longer"
            prior = n == "7568399" and r["tm_status"] == "matched"
            out.append(
                dict(
                    pmcid=r["pmcid"],
                    panel=panel,
                    material=r["material"],
                    temperature_c=r["temperature_c"],
                    reference_min=x,
                    half_min=y,
                    ratio=ratio,
                    direction=sign,
                    near=int(0.9 <= ratio <= 1.1) if ratio else "",
                    prior_main=int(prior),
                    tm_status=r["tm_status"],
                    paired_source=int(n in PAIRED),
                    status=state,
                    bound_direction=bound,
                    reference_key=ref["material"],
                    locator=r["locator"],
                )
            )
    return out


def summarize(cases):
    out = []
    for pm, g in grouped(cases, "pmcid").items():
        valid = [r for r in g if r["status"] == "reported"]
        out.append(
            dict(
                pmcid=pm,
                panels=len(grouped(g, "panel")),
                slots=len(g),
                reported=len(valid),
                shorter=sum(r["direction"] == "shorter" for r in valid),
                longer=sum(r["direction"] == "longer" for r in valid),
                equal=sum(r["direction"] == "equal" for r in valid),
                near=sum(r["near"] for r in valid),
                prior_main=sum(r["prior_main"] for r in valid),
                unmatched_tm=sum(r["tm_status"] == "not_matched" for r in valid),
                matched_tm=sum(r["tm_status"] == "matched" for r in valid),
                other=len(g) - len(valid),
                paired_source=g[0]["paired_source"],
            )
        )
    return out


def verify(name, rows):
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    path = HERE / f"{name}.csv"
    if not path.exists():
        path.write_text(buf.getvalue())
    assert path.read_bytes() == buf.getvalue().encode(), name


def run():
    raw = source()
    cases = compare(raw)
    summary = summarize(cases)
    assert len({(r["panel"], r["material"]) for r in raw}) == len(raw)
    assert len(raw) == len(cases) + len(grouped(raw, "panel"))
    expected = read(HERE.parent / "v9_external/thermal.csv")
    previous = {
        (r["pmcid"], int(r["temperature_c"]), float(r["half_min"]))
        for r in expected
        if r["pmcid"] == "PMC7568399" and r["reference"] == "0"
    }
    assert previous == {
        (r["pmcid"], r["temperature_c"], r["half_min"]) for r in cases if r["prior_main"]
    }
    assert (len(raw), len(cases), len(summary)) == (173, 146, 16)
    assert "pH 4.5" in text(article("8867573").findall(".//body//p")[32])
    assert Counter(r["status"] for r in cases) == {
        "reported": 69,
        "threshold": 24,
        "historical": 23,
        "beyond_window": 13,
        "missing": 6,
        "state_change": 6,
        "censored": 3,
        "host_change": 1,
        "assay_context": 1,
    }
    valid = [r for r in cases if r["status"] == "reported"]
    assert Counter(r["direction"] for r in valid) == {"shorter": 17, "longer": 52}
    assert len({r["pmcid"] for r in valid if r["direction"] == "shorter"}) == 6
    assert sum(r["near"] for r in valid) == 13
    assert Counter(r["bound_direction"] for r in cases if r["status"] == "censored") == {
        "shorter": 2,
        "longer": 1,
    }
    assert all(not r["ratio"] for r in cases if r["status"] in {"missing", "censored"})
    assert Counter(r["tm_status"] for r in valid) == {
        "not_matched": 54,
        "method_conflict": 5,
        "matched": 10,
    }
    for name, rows in [("rows", raw), ("comparisons", cases), ("summary", summary)]:
        verify(name, rows)
    print(len(raw), len(cases), len(summary), Counter(r["status"] for r in cases))
    print({k: sum(r[k] for r in summary) for k in summary[0] if k != "pmcid"})


if __name__ == "__main__":
    run()
