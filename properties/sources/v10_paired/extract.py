"""Audit anonymised within-material evidence across multiple assay environments."""

import csv
import hashlib
import math
import re
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parents[2]


def records(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def papers():
    src = {}
    for batch in ["v6_literature", "v8_external", "v9_external", "v10_external"]:
        path = ROOT.parent / batch
        open_ids = {p["pmcid"] for p in records(path / "papers.csv") if p["partition"] == "open"}
        for r in records(path / "documents.csv"):
            if r["kind"] == "article" and r["pmcid"] in open_ids:
                assert r["pmcid"] not in src
                src[r["pmcid"]] = r
    return src


def rows():
    sources = papers()
    result = []

    def table(n, t):
        nonlocal pm, sha, tid
        pm = "PMC" + n
        src = sources[pm]
        raw = (BASE / src["local_file"]).read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        assert sha == src["sha256"]
        el = ET.fromstring(raw).findall(".//table-wrap")[t - 1]
        assert re.sub(r"\D", "", "".join(el.find("label").itertext())) == str(t)
        tid = t
        return [[c for c in tr] for tr in el.findall(".//tr")]

    def val(i, j):
        return " ".join("".join(tab[i - 1][j - 1].itertext()).split())

    def add(
        i,
        j,
        m,
        ref,
        T,
        ph="",
        unit="min",
        quality="reported",
        group="A",
        axis="temperature",
        raw=None,
        suffix="",
    ):
        raw = val(i, j) if raw is None else raw
        if raw in ("", "-"):
            quality = "not_reported"
        if raw.startswith(">"):
            quality = "lower_bound"
        duration = (
            ""
            if quality in ("not_reported", "lower_bound")
            else round(
                float(re.match(r"[0-9.]+", raw)[0]) * {"min": 1, "h": 60, "day": 1440}[unit], 8
            )
        )
        result.append(
            dict(
                pmcid=pm,
                panel=pm + "_" + axis + "_" + group,
                axis=axis,
                material=f"m{m}",
                reference=int(ref),
                temperature_c=T,
                ph=ph,
                half_raw=raw,
                unit=unit,
                half_min=duration,
                quality=quality,
                locator=f"Table {tid} r{i} c{j}" + suffix,
                source_sha256=sha,
            )
        )

    pm = sha = tid = None
    tab = table("7492553", 2)
    for i in range(3, 7):
        assert val(i, 1) == val(i + 7, 1)
        for j in range(2, 7):
            add(i, j, i, i == 3, int(val(2, j)), 7.5)
            add(i + 7, j, i, i == 3, 50, int(val(8, j)), axis="ph")
    tab = table("7568399", 1)
    link = val(4, 1).rstrip("c")
    for i in range(2, 24):
        add(i, 5, i, i == 2, 55, 7.5)
    tab = table("7568399", 2)
    assert link in val(3, 2)
    for i in range(2, 14):
        add(i, 3, {2: 2, 3: 4}.get(i, i + 30), i == 2, 57, 7.5)
    tab = table("9852402", 1)
    for i in range(2, 6):
        for j, T in [(3, 60), (4, 65)]:
            raw = val(i, j)
            add(
                i,
                j,
                i,
                i == 2,
                T,
                7,
                quality="beyond_window" if float(raw.split()[0]) > 40 else "reported",
            )
    tab = table("5478988", 1)
    for i in range(3, 13):
        for j, T in [(2, 40), (3, 50)]:
            add(i, j, i, i == 3, T, 9, quality="other_parent" if i == 4 else "reported")
    tab = table("12967774", 3)
    for j, T in [(3, 50), (4, 60)]:
        values = tab[1][j - 1].findall("p")
        assert len(values) == 5
        for k, p in enumerate(values, 1):
            add(2, j, k, k == 1, T, raw=p.text, suffix=f" p{k}")
    tab = table("11618197", 2)
    for i in range(3, 9):
        for j in range(2, 6):
            u = {"a": "day", "b": "h", "c": "min"}[val(i, j)[-1]]
            add(i, j, j, j == 2, int(val(i, 1)), 6, u)
    tab = table("4347658", 1)
    for i in range(3, 10):
        for j, T in enumerate([50, 60, 65, 70], 4):
            group = "A" if i <= 5 else "B" if i <= 7 else "C"
            u = "day" if val(i, j).endswith("days") else "h"
            add(i, j, i, i in [3, 6, 8], T, 4.85, u, group=group)
    tab = table("8745443", 1)
    for i in range(2, 6):
        raw = val(i, 6).split("/")
        assert len(raw) == 3
        for k, T in enumerate([60, 65, 70]):
            q = "text_conflict" if i == 2 and T == 65 else "reported"
            add(i, 6, i, i == 2, T, quality=q, raw=raw[k], suffix=f" field{k + 1}")
    tab = table("11380507", 2)
    for i in range(2, 6):
        for j, T in [(6, 55), (7, 80)]:
            add(i, j, i, i == 2, T, quality="endpoint_conflict" if i == 5 else "reported")
    tab = table("7045587", 3)
    for i in range(3, 17):
        for T in [80, 90]:
            j = len(tab[i - 1]) - int(T == 80)
            add(
                i,
                j,
                i if i < 10 else i - 7,
                i in [3, 10],
                T,
                quality="sampled_near_half",
                group="A" if i < 10 else "B",
            )
    tab = table("2914677", 5)
    for i in range(4, 7):
        for j, p in [(3, 4), (5, 6.5), (7, 8)]:
            add(i, j, i, False, 50, p, quality="distinct_parents", axis="ph")
    tab = table("7435748", 1)
    for i in range(3, 8):
        for j, T in enumerate([60, 70, 80], 2):
            add(i, j, i, False, T, quality="external_reference")
    tab = table("7866670", 1)
    for i in range(2, 5):
        for j in [2, 3]:
            add(i, j, j, j == 2, int(val(i, 1)), quality="immobilization")
    tab = table("8867573", 1)
    for i in range(2, 6):
        for j, T in enumerate([80, 70, 60], 2):
            add(i, j, i, i == 2, T, 7.5, "h", quality="assay_context" if i == 5 else "reported")
    tab = table("10992289", 2)
    assert "60" in val(1, 2) and "65" in val(1, 3)
    labels = [val(i, 1) for i in range(3, 9)]
    for i in range(3, 9):
        for j, T in [(3, 60), (5, 65)]:
            add(i, j, i, i == 3, T, 6 if T == 60 else "", "h")
    tab = table("10992289", 3)
    assert labels == [val(i, 1) for i in range(3, 9)]
    assert "4.5" in val(1, 2) and "5.0" in val(1, 3)
    for i in range(3, 9):
        for j, ph in [(3, 4.5), (5, 5.0)]:
            add(i, j, i, i == 3, "", ph, "h", axis="ph")
    return result


def group(rows, *keys):
    out = defaultdict(list)
    for r in rows:
        out[tuple(r[k] for k in keys)].append(r)
    return out


def compare(cells):
    pairs = []
    for (panel, T, p), rows in group(cells, "panel", "temperature_c", "ph").items():
        refs = [r for r in rows if r["reference"] and r["quality"] == "reported"]
        if not refs:
            continue
        (ref,) = refs
        for r in rows:
            if r["reference"] or r["quality"] != "reported":
                continue
            pm = r["pmcid"]
            old = {"PMC11618197": "v7", "PMC4347658": "v7", "PMC11380507": "v8"}.get(pm, "none")
            if pm == "PMC7492553" and r["axis"] == "temperature":
                old = "v9"
            if pm == "PMC7568399" and (
                r["material"] == "m4" or T == 57 and r["material"] in {"m37", "m41", "m42", "m43"}
            ):
                old = "v9"
            ratio = r["half_min"] / ref["half_min"]
            pairs.append(
                dict(
                    pmcid=pm,
                    panel=panel,
                    axis=r["axis"],
                    material=r["material"],
                    reference=ref["material"],
                    temperature_c=T,
                    ph=p,
                    half_min=r["half_min"],
                    reference_min=ref["half_min"],
                    ratio=ratio,
                    log_ratio=math.log(ratio),
                    quality="temperature_unknown" if T == "" else "reported",
                    locator=r["locator"] + " | " + ref["locator"],
                    legacy=old,
                )
            )
    for rows in group(pairs, "panel", "material").values():
        if len(rows) == 1:
            rows[0]["quality"] = "one_condition"
    return pairs


def summarize(cells, pairs):
    for (pm, axis), source in group(cells, "pmcid", "axis").items():
        valid = [
            r
            for r in pairs
            if r["pmcid"] == pm and r["axis"] == axis and r["quality"] == "reported"
        ]
        masks = group(valid, "panel", "material")
        spans = [
            max(r["log_ratio"] for r in rows) - min(r["log_ratio"] for r in rows)
            for rows in masks.values()
        ]
        yield dict(
            pmcid=pm,
            axis=axis,
            source_cells=len(source),
            matched_series=len(masks),
            n_pairs=len(valid),
            prior_pairs=sum(r["legacy"] != "none" for r in valid),
            shorter=sum(r["ratio"] < 1 for r in valid),
            near=sum(0.9 <= r["ratio"] <= 1.1 for r in valid),
            median_log_span=median(spans) if spans else "",
        )


def main():
    raw = rows()
    pairs = compare(raw)
    studies = list(summarize(raw, pairs))
    for name, data in [("cells", raw), ("pairs", pairs), ("studies", studies)]:
        dest = ROOT / f"{name}.csv"
        import io

        buf = io.StringIO()
        writer = csv.DictWriter(buf, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
        if "--write" in sys.argv:
            dest.write_text(buf.getvalue())
        if dest.read_bytes() != buf.getvalue().encode():
            raise ValueError(name)
        print(name, len(data))


if __name__ == "__main__":
    main()
