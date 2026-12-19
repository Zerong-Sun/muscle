"""Three fixed public retrospective reference screens, separate from every fitted dataset."""

import csv
import hashlib
import json
import sqlite3
import urllib.request
import xml.etree.ElementTree as ET
from contextlib import closing
from pathlib import Path

# From public OA article XML, not individual constructs or model predictions.
# ID, DOI, sha256 of v1 JATS, original location, reason for excluding from validation.
PUBLIC = (
    (
        "PMC8612802",
        "10.1155/2021/9964337",
        "e12b27b728f3a27e139ab5f8d3c065cf313550a0353c20ae7fbfdd3ec0ca4347",
        "Table 2",
        "crude_extract_indirect_time_ratio",
    ),
    (
        "PMC5356311",
        "10.1186/s13068-017-0744-x",
        "6998b93e6ebedf4dc78b1a878033d6627cbc774a9b47db0f3ca016ac2def3ebf",
        "Fig. 5a",
        "different_reference_normalization",
    ),
    (
        "PMC5972935",
        "10.1080/21655979.2017.1308992",
        "d08b7ab70b4845a7886c941821558c8946ed869a6872cccc8e79553783000909",
        "Fig. 4",
        "caption_and_methods_buffer_disagreement",
    ),
)
# Anbesaw 2021 Table 2, CC BY. Columns are the published reference duration in
# seconds, five observed durations and five reported percentages for a crude extract.
# Keep only four alkaline rows. No inference of a purified protein activity label.
TABLE = (
    (8, 45, (47, 50, 55, 60, 480), (95.74, 90, 81.81, 75, 9.38)),
    (9, 45, (45, 46, 45, 45, 51), (100, 97.83, 100, 100, 88.24)),
    (10, 46, (46, 46, 47, 48, 50), (100, 100, 97.87, 95.83, 92)),
    (11, 109, (116, 143, 208, 463, 600), (93.97, 76.22, 52.40, 23.54, 18.16)),
)


def check_article(pmc, data):
    _, doi, expected, *_ = next(r for r in PUBLIC if r[0] == pmc)
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("Source version changed")
    doc = ET.fromstring(data)
    if doi not in {v.text for v in doc.findall(".//article-id")}:
        raise ValueError("Wrong source")

    def text(el):
        return " ".join("".join(el.itertext()).split())

    if pmc == "PMC8612802":
        t = next(t for t in doc.iter("table-wrap") if text(t.find("label")) == "Table 2")
        rows = [[float(text(c)) for c in r] for r in t.findall(".//tbody/tr")]
        expected_rows = [
            [ph, start, 100, *[v for pair in zip(s, y, strict=True) for v in pair]]
            for ph, start, s, y in TABLE
        ]
        if [r for r in rows if r[0] >= 8] != expected_rows:
            raise ValueError("Table changed")
    if pmc == "PMC5356311" and not any(
        "1 min incubation" in text(f) and "pH 5" in text(f) for f in doc.iter("fig")
    ):
        raise ValueError("Recheck reference")
    if pmc == "PMC5972935" and not (
        any("40 mM" in text(f) and "pH stability" in text(f) for f in doc.iter("fig"))
        and any("50 mM" in text(p) and "pH stability" in text(p) for p in doc.iter("p"))
    ):
        raise ValueError("Recheck metadata")
    return expected


def verify_online():
    # Only the three pinned public files are requested. The offline build never calls this.
    results = {}
    for pmc, *_ in PUBLIC:
        url = f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}.1/{pmc}.1.xml"
        with urllib.request.urlopen(url, timeout=30) as resp:
            results[pmc] = check_article(pmc, resp.read())
    return results


def run_audit(outputs: Path):
    root = outputs / "alkaliprotein"
    docs = {}
    for name, path in [
        ("local", root / "local-v0.6.2-sequence-review/observations.csv"),
        (
            "external",
            root
            / "aggregation-review-2026-12-13/hf-reference/external_validation"
            / "2026-12-09/alkaliprotein_external_test.csv",
        ),
    ]:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            docs[name] = [" ".join(r.values()).casefold() for r in csv.DictReader(stream)]
    db = outputs / "alkali-mac-training/ephod-training/data/training.sqlite"
    with closing(sqlite3.connect(db.resolve().as_uri() + "?mode=ro", uri=True)) as con:
        docs["supplement"] = [
            str(r).casefold() for r in con.execute("SELECT * FROM supplemental_reference_evidence")
        ]
    sources = []
    for pmc, doi, digest, location, exclusion in PUBLIC:
        hits = {k: sum(doi in r or pmc.casefold() in r for r in data) for k, data in docs.items()}
        sources.append(
            dict(
                pmc=pmc,
                doi=doi,
                article_xml_sha256=digest,
                locator=location,
                link=f"https://pmc.ncbi.nlm.nih.gov/articles/{pmc}/",
                explicit_id_hits=hits,
                retrospective_only=True,
                exclusion=exclusion,
                eligible=False,
            )
        )
    error = [
        abs(100 * start / t - reported)
        for _, start, times, measures in TABLE
        for t, reported in zip(times, measures, strict=True)
    ]
    return dict(
        sources=sources,
        screened_rows={k: len(v) for k, v in docs.items()},
        time_ratio_check=dict(
            contrasts=len(error),
            within_001pp=sum(x <= 0.01 for x in error),
            maximum_difference_pp=max(error),
            above_half_last_decimal=sum(x > 0.005 + 1e-10 for x in error),
        ),
        added_validation_rows=0,
        scope="Purposive review of three public articles. "
        "A DOI/PMCID miss cannot establish independence. Ratios are indirect and reference only.",
    )


if __name__ == "__main__":
    print(json.dumps(verify_online(), indent=2))
