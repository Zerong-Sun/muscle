"""Separate checks on three archival supplements. Never merge with the 69 table comparisons."""

import hashlib
import math
import re
import zipfile
from collections import Counter, defaultdict

import pymupdf

if __package__:
    from .check import HERE, HOME, article, read, text, verify
else:
    from check import HERE, HOME, article, read, text, verify


def pdf(pm):
    article(pm)
    (src,) = [
        r
        for r in read(HERE.parent / "v10_external/documents.csv")
        if r["pmcid"] == "PMC" + pm and r["kind"] == "supplement"
    ]
    assert src["status"] == "verified" and "/open/" in src["local_file"]
    f = HOME / src["local_file"]
    assert hashlib.sha256(f.read_bytes()).hexdigest() == src["sha256"]
    if f.suffix == ".zip":
        with zipfile.ZipFile(f) as z:
            (name,) = z.namelist()
            assert name == "marinedrugs-4009082-supplementary.pdf"
            return pymupdf.open(stream=z.read(name), filetype="pdf")
    return pymupdf.open(f)


def para(n, k):
    return text(article(n).findall(".//body//p")[k - 1])


def record(pm, material, temp, raw, unit, reference, base, kind, quality, loc, rate="", note=""):
    number = float(raw) if raw[0].isdigit() else ""
    minutes = number * (60 if unit == "h" else 1) if number else ""
    ratio = minutes / base if not reference and minutes and base else ""
    direction = ("longer" if ratio > 1 else "shorter" if ratio < 1 else "equal") if ratio else ""
    return dict(
        pmcid="PMC" + pm,
        material=material,
        reference=int(reference),
        temperature_c=temp,
        half_raw=raw,
        half_unit=unit,
        half_min=minutes,
        bound=raw[0] if raw[0] in "<>" else "",
        ratio=ratio,
        direction=direction,
        near=int(0.9 <= ratio <= 1.1) if ratio else "",
        kd_per_hour=rate,
        subgroup=kind,
        status="reference" if reference else quality,
        locator=loc,
        note=note,
    )


def s4():
    n = "13042536"
    f = pdf(n)
    assert "36.16 min" in f[8].get_text() and "36.16 min" in para(n, 14)
    assert "Table S4" in f[33].get_text() and "142 combinatorial" in para(n, 22)
    assert "1033.8" in para(n, 22) and "37°C" in para(n, 55)
    result = []
    keys = set()
    sizes = Counter()
    for pg, count in [(34, 47), (35, 49), (36, 49), (37, 7)]:
        by = defaultdict(list)
        for word in f[pg - 1].get_text("words"):
            by[word[5]].append(word)
        idx = 0
        for group in by.values():
            last = group[-1]
            if not re.fullmatch(r"[0-9]+\.[0-9]", last[4]):
                continue
            assert last[0] > 440
            (label,) = [w[4] for w in group if abs(w[1] - last[1]) < 1 and w[0] < 110]
            key = tuple(sorted(label.split("/")))
            assert key not in keys
            keys.add(key)
            ref = not result
            size = 0 if ref else len(key)
            sizes[size] += 1
            idx += 1
            raw = last[4]
            if ref:
                assert raw == "36.1"
            groupname = "reference" if ref else "single" if size == 1 else "combined"
            note = "ref_text_36.16" if ref else "text_1033.8" if raw == "1033.7" else ""
            result.append(
                record(
                    n,
                    f"r{len(result) + 1}",
                    37,
                    raw,
                    "min",
                    ref,
                    36.1,
                    groupname,
                    "preselected",
                    f"S4 PDF p{pg} data row {idx}",
                    note=note,
                )
            )
        assert idx == count
    assert sizes == {0: 1, 1: 9, 2: 29, 3: 18, 4: 38, 5: 30, 6: 16, 7: 8, 8: 2, 9: 1}
    assert all(r["half_min"] > 36.16 * 1.1 for r in result[1:])
    assert min(r["half_min"] for r in result[1:]) == 45.3
    assert sum(r["half_min"] > 120 for r in result) == 99
    return result


def s2():
    n = "12843337"
    f = pdf(n)
    words = f[2].get_text("words")
    assert "Table S2" in f[2].get_text()
    assert "16 h" in para(n, 26) and "129 min" in para(n, 10)
    rates = [w for w in words if 578 < w[1] < 586 and w[0] > 150]
    times = [w for w in words if 619 < w[1] < 626 and w[0] > 150]
    assert len(times) == len(rates) == 7
    out = []
    for j, (rate, t) in enumerate(zip(rates, times, strict=True), 2):
        assert abs(rate[0] - t[0]) < 3
        low = 60 * math.log(2) / (float(rate[4]) + 0.005)
        high = 60 * math.log(2) / (float(rate[4]) - 0.005)
        ok = low <= float(t[4]) + 0.5 and high >= float(t[4]) - 0.5
        if j == 2:
            assert t[4] == "122"
        out.append(
            record(
                n,
                f"c{j}",
                40,
                t[4],
                "min",
                j == 2,
                122,
                "rate_check",
                "checked" if ok else "rate_conflict",
                f"S2 ZIP PDF p3 c{j}",
                rate=rate[4],
            )
        )
    assert [r["material"] for r in out if r["status"] == "rate_conflict"] == ["c7"]
    assert Counter(r["direction"] for r in out if r["status"] == "checked") == {
        "longer": 3,
        "equal": 1,
        "shorter": 1,
    }
    assert sum(r["near"] for r in out if r["status"] == "checked") == 3
    return out


def multi():
    n = "10332459"
    f = pdf(n)
    assert "Supplementary Table 4" in f[6].get_text() and "intervals of 1 h" in para(n, 9)
    words = f[6].get_text("words")
    ids = [w for w in words if w[1] > 100 and w[4].startswith("TrL")]
    assert len({w[4] for w in ids}) == len(ids) == 19
    out = []
    for i, w in enumerate(ids, 1):
        ref = w[4] == "TrLipE"
        block = [70, 229, 393]
        k = next(idx for idx, x in enumerate(block, 1) if abs(w[0] - x) < 2)
        head = 305 if w[1] > 305 else 82

        def nearby(y, left=w[0]):
            return [
                a[4]
                for a in words
                if abs(a[1] - y) < 1.5
                and 15 < a[0] - left < 151
                and re.fullmatch(r"[<>]?\d+", a[4])
            ]

        values = nearby(w[1])
        temps = list(map(int, nearby(head)))
        assert temps == ([75, 85, 95] if ref else [60, 70, 80] if head == 305 else [50, 60, 70])
        for temp, val in zip(temps, values, strict=True):
            row = 7 if head == 305 else int(round((w[1] - 114) / 31.8)) + 1
            out.append(
                record(
                    n,
                    f"m{i}",
                    temp,
                    val,
                    "h",
                    ref,
                    None,
                    "temperature_series",
                    "no_matched_temperature",
                    f"Supplementary Table 4 PDF p7 block {k} r{row} {temp}C",
                )
            )
    assert len(out) == 57 and sum(bool(r["bound"]) for r in out) == 4
    assert not {r["temperature_c"] for r in out if r["reference"]} & {
        r["temperature_c"] for r in out if not r["reference"]
    }
    return out


if __name__ == "__main__":
    records = s4() + s2() + multi()
    assert len({(r["pmcid"], r["material"], r["temperature_c"]) for r in records}) == 216
    verify("extra", records)
    print(len(records), Counter(r["status"] for r in records))
