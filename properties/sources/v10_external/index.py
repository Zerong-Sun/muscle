"""Release a checked manifest, without modifying the preceding version."""

import csv
import json
from xml.etree import ElementTree as ET

from catalogue import sha, tables
from collect import CACHE, EXCLUDE, SOURCE, save, selected
from screen import key


def manifest():
    selection = list(selected())
    papers, docs, index = [], [], []

    quarantined = []
    seen = set()
    with (SOURCE.parent / "v6_literature/papers.csv").open() as fp:
        for item in csv.DictReader(fp):
            seen.update([item["pmcid"], item["pmid"], item["doi"].lower(), key(item["title"])])
    with (SOURCE.parent / "v8_external/papers.csv").open() as fp:
        for item in csv.DictReader(fp):
            seen.update([item["pmcid"], item["pmid"], item["doi"].lower(), key(item["title"])])
    hits = json.loads((CACHE / "hits.json").read_text())
    with (SOURCE.parent / "v9_external/papers.csv").open() as fp:
        for item in csv.DictReader(fp):
            seen.update([item["pmcid"], item["pmid"], item["doi"].lower(), key(item["title"])])
    for r in selection:
        pm = r["pmcid"]
        files = json.loads((CACHE / "checks" / (pm + ".json")).read_text())
        for f in list(files):
            if f["status"] != "verified":
                assert (pm, f["kind"], f["filename"]) == (
                    "PMC5203636",
                    "supplement",
                    "supp_83_2_e02624-16__index.html",
                )
                quarantined.append(
                    {k: f[k] for k in ["pmcid", "filename", "url", "status", "error"]}
                )
                files.remove(f)
        assert files[0]["kind"] == "article" and files[0]["url"] == r["xml_url"]
        for f in files:
            assert f["pmcid"] == pm and f["status"] == "verified"
            assert sha(f["local_file"]) == f["sha256"]
            docs.append(f)
        root = ET.parse(files[0]["local_file"]).getroot()
        ids = {
            x.get("pub-id-type"): x.text for x in root.findall("./front/article-meta/article-id")
        }
        assert ids["doi"].lower() == r["doi"].lower() and ids["pmid"] == str(r["pmid"])
        keys = {pm, str(r["pmid"]), r["doi"].lower(), key(r["title"])}
        assert not seen.intersection(keys)
        seen.update(keys)
        tabs = list(tables(pm, root))
        index.extend(tabs)
        topic = r["topic"]
        papers.append(
            dict(
                pmcid=pm,
                pmid=r["pmid"],
                doi=r["doi"].lower(),
                title=r["title"],
                citation=r["citation"],
                topic=topic,
                topic_zh="跨研究与多温度复核",
                license_code=r["license_code"] or "check_article",
                partition="open",
                n_supplements=len(files) - 1,
                n_tables=len(tabs),
                url=f"https://pmc.ncbi.nlm.nih.gov/articles/{pm}/",
                review_status="screened",
                n_paired="",
                article_type=root.get("article-type"),
                discovery="Europe PMC" if str(r["pmid"]) in hits else "targeted",
                version=r["version"],
                open_access=r["is_pmc_openaccess"],
                retracted=r["is_retracted"],
                metadata_url=f"https://pmc-oa-opendata.s3.amazonaws.com/metadata/{pm}.{r['version']}.json",
            )
        )
    assert len({f["sha256"] for f in docs}) == len(docs)
    origins = {r["pmcid"] for r in papers}
    screening = []
    for pm in (SOURCE / "candidates.txt").read_text().split():
        info = json.loads((CACHE / "metadata" / (pm + ".json")).read_text())["records"]
        latest = max(info, key=lambda r: int(r["version"]), default={})
        status = (
            "accepted"
            if pm in origins
            else "scope"
            if pm in EXCLUDE
            else "not_open_or_incomplete"
            if not latest.get("is_pmc_openaccess") or not latest.get("xml_url")
            else "identity_or_metadata_filter"
        )
        screening.append(
            dict(
                pmcid=pm,
                status=status,
                version=latest.get("version"),
                doi=latest.get("doi"),
                license=latest.get("license_code"),
            )
        )
    for name, data in [
        ("papers", papers),
        ("documents", docs),
        ("table_index", index),
        ("screen", screening),
        ("quarantine", quarantined),
    ]:
        save(name + ".csv", data)
        print(name, len(data))
    print(sum(bool(p["n_supplements"]) for p in papers), "with attachments")


if __name__ == "__main__":
    manifest()
