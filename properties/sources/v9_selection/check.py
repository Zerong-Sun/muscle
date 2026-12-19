"""Verify source hashes, signs and paragraph locations for the 18 audited studies."""

import csv
import hashlib
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EV = ROOT / "evaluations/2026-12-18"


def read(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def check():
    audit = read(HERE / "sample.csv")
    assert len(audit) == len({r["pmcid"] for r in audit}) == 18
    for phase, folder, source, field in [
        ("v7", "v6_literature", "predictions", "observed"),
        ("v8", "v8_external", "cases", "y"),
    ]:
        papers = [r for r in audit if r["phase"] == phase]
        data = [
            r
            for r in read(EV / phase / (source + ".csv"))
            if r["task"] == "thermal" and r.get("model", "tm_median") == "tm_median"
        ]
        ids = {r["pmcid"] for r in papers}
        assert len(ids) == 9 and ids == {r["pmcid"] for r in data}
        parent = HERE.parent / folder
        open_ids = {r["pmcid"] for r in read(parent / "papers.csv") if r["partition"] == "open"}
        assert ids <= open_ids
        xml = {}
        for doc in read(parent / "documents.csv"):
            if doc["pmcid"] not in ids:
                continue
            f = ROOT / doc["local_file"]
            assert hashlib.sha256(f.read_bytes()).hexdigest() == doc["sha256"]
            if doc["kind"] == "article":
                xml[doc["pmcid"]] = ET.parse(f)
        counts = Counter()
        for p in papers:
            pm = p["pmcid"]
            para = xml[pm].findall(".//body//p")[int(p["p_index"]) - 1]
            text = " ".join("".join(para.itertext()).split())
            assert p["anchor"] in text, (pm, p["anchor"])
            vals = [float(r[field]) for r in data if r["pmcid"] == pm]
            assert len(vals) == int(p["n_comparisons"])
            assert sum(v < 0 for v in vals) == int(p["shorter"])
            assert sum(v == 0 for v in vals) == int(p["unchanged"])
            assert sum(v > 0 for v in vals) == int(p["longer"])
            assert all(p[k].strip() for k in ("locator", "selection_zh", "limits_zh"))
            counts[p["category"]] += len(vals)
        print(phase, len(data), sum(float(r[field]) < 0 for r in data), counts)


if __name__ == "__main__":
    check()
