"""Verify the selected published cells in memory. No article or image files are written.

Use this optional network refresh in an empty destination. The standard offline
build uses the compact factual cell ledger and bibliographic decisions instead.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
QUEUE = ROOT / "prd/alkali/ph_window_tasks/inputs/F_sources.csv"
AUDIT = HERE.parents[1] / "ph_window"
PRIMARY = AUDIT / "primary"
REVIEW = ROOT / "outputs/alkali-mac-training/optimization-v2/source-review"
API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"


def read(p, sep=","):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=sep))


def write(p, rows):
    with p.open("x", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def fetch(url):
    # Never pipe multiple failed partial responses into one XML document.
    for _ in range(3):
        resp = subprocess.run(["curl", "--max-time", "38", "-fsSL", url], capture_output=True)
        if not resp.returncode:
            return resp.stdout
    raise OSError(f"Could not retrieve {url}")


def xmltext(node):
    return " ".join("".join(node.itertext()).split()) if node is not None else ""


def bibliographic(sources):
    # One unrelated title is outside this material review. No abstract was used for it.
    ids = [s["pmcid"] for s in sources if s["pmcid"] != "PMC2488336"]
    meta = {}
    for i in range(0, len(ids), 24):
        keys = ids[i : i + 24]
        url = (
            API
            + "?"
            + urlencode(
                dict(
                    query=" OR ".join("PMCID:" + v for v in keys),
                    resultType="core",
                    format="json",
                    pageSize=70,
                )
            )
        )
        records = json.loads(fetch(url))["resultList"]["result"]
        for r in records:
            k = r["pmcid"]
            if k in keys:
                a = r.get("abstractText", "")
                meta[k] = dict(
                    pmcid=k,
                    doi=r.get("doi", "").lower(),
                    licence=r.get("license") or "unknown",
                    abstract_chars=len(a),
                    abstract_sha256=sha(a.encode()) if a else "",
                )
    assert meta.keys() == set(ids)
    return [meta[k] for k in ids]


def extract(index, source, cache):
    pmc = source["pmcid"]
    name = pmc + ".xml"
    url = f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}.1/{pmc}.1.xml"
    body = (cache / name).read_bytes() if cache and (cache / name).is_file() else fetch(url)
    a = ET.fromstring(body)
    assert xmltext(a.find(".//article-id[@pub-id-type='doi']")).lower() == source["doi"]
    license_url = re.search(
        r"https?://creativecommons.org/licenses/[a-z-]+/[.0-9]+/", xmltext(a.find(".//license"))
    )[0]
    tables = a.findall(".//table-wrap")
    fig = a.findall(".//fig")
    s = dict(
        pmcid=pmc,
        doi=source["doi"],
        xml=url,
        sha256=sha(body),
        licence=license_url,
        n_tables=len(tables),
        n_figures=len(fig),
        n_supplement_blocks=len(a.findall(".//supplementary-material"))
        + len(a.findall(".//inline-supplementary-material")),
    )
    base = f"https://pmc.ncbi.nlm.nih.gov/articles/{pmc}/"
    cells = []

    def add(loc, raw, anchor, side="", kind="table"):
        cells.append(
            dict(
                pmcid=pmc,
                locator=loc,
                raw=raw,
                reporting=kind,
                original_type=side,
                source=base + "#" + anchor,
            )
        )

    def table(n, i, j, side=""):
        t = tables[n - 1]
        r = t.findall(".//tr")[i - 1]
        token = xmltext(r[j - 1])
        assert re.match(r"^\d+(?:\.\d+)?%?\s*±", token), token
        add(f"T{n}.r{i}.c{j}", token, t.get("id"), side)

    if index <= 7:
        orig = [r for r in read(PRIMARY / "papers.csv") if "PMC" + r["pmcid"] == pmc][0]
        assert s["sha256"] == orig["sha256"]
        for r in read(PRIMARY / "cells.csv"):
            if "PMC" + r["pmcid"] == pmc:
                table(int(r["table"]), int(r["tr_1based"]), int(r["cell_1based"]), r["type"])
    if index == 8:
        b = next(
            xmltext(p)
            for p in a.findall(".//p")
            if "98.26%" in xmltext(p) and "58.44%" in xmltext(p)
        )
        for kind, tokens in (
            ("sol", ["98.26%", "58.44%", "82.66%"]),
            ("ans", ["1085", "2009.5", "3574"]),
        ):
            if kind == "ans":
                b = next(xmltext(p) for p in a.findall(".//p") if "2009.5" in xmltext(p))
            for arm, tok in zip(["WPI", "MBPI", "pHMBPI"], tokens, strict=True):
                assert tok in b
                add(f"Fig1.text.{kind}.{arm}", tok, fig[0].get("id"), kind="text")
    if index == 9:
        for i in (2, 3):
            table(5, i, 2)
            table(8, 2, i)
    if index == 10:
        b = next(
            xmltext(p) for p in a.findall(".//p") if "41.6%" in xmltext(p) and "35.8%" in xmltext(p)
        )
        for j, x in enumerate(["20.4%", "21.3%", "41.6%", "35.8%", "53.8%"]):
            assert x in b
            add("Fig3.pH12.v" + str(j + 2), x, fig[2].get("id"), kind="text")
        for j, x in enumerate(["71.3%", "0.4%"]):
            assert x in b
            add("Fig3.native.v" + str(j), x, fig[2].get("id"), kind="text")
    if index == 12:
        for j in (2, 3):
            for i in (3, 8, 14):
                table(2, i, j)
    return s, cells


def run(out, cache=None):
    out.mkdir(parents=True, exist_ok=True)
    sources = read(QUEUE)
    assert [r["batch"] for r in sources] == ["F00"] * 7 + ["F01"] * 5 + ["F02"] * 72
    meta = bibliographic(sources[12:])
    write(out / "abstracts.csv", meta)
    with ThreadPoolExecutor(max_workers=3) as ex:
        docs = list(ex.map(lambda it: extract(it[0], it[1], cache), enumerate(sources[:12], 1)))
    write(out / "source_versions.csv", [s for s, _ in docs])
    write(out / "selected_cells.csv", [r for _, rows in docs for r in rows])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--xml-dir", type=Path)
    args = parser.parse_args()
    run(args.out, args.xml_dir)
