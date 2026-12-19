"""Immutable intake manifests. Run after approved selection, metadata checks and downloads."""

import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

from acquire import OUT, ROOT, chosen
from screen import key
from search import FILTER, QUERIES

TOPIC = {
    "reserve": "外部候选",
    "chem": "抗体化学修饰",
    "function": "抗体功能与聚集",
    "formulation": "抗体制剂稳定性",
    "md": "工业酶与分子动力学",
    "ph_tm": "酸碱与热稳定性",
    "pressure": "压力与蛋白质物性",
    "xylanase": "木聚糖酶",
    "amylase": "淀粉酶与纤维素酶",
    "lipase": "脂肪酶",
}
FLAGS = {
    "chemical": r"deamid|oxida|isomeri[sz]|glycat|succinimide|chemical modif",
    "physical": r"\bsec\b|monomer|aggregate|size exclusion|size-exclusion",
    "function": r"binding|potency|residual activ|relative activ|specific activ",
    "heat": r"melting|thermal|thermostab|\btm\b|half.life|inactivation",
    "ph": r"\bph\b|alkaline|acidi[tc]",
    "pressure": r"MPa|\bkbar\b|pressure",
    "simulation": r"\bMD\b|simulat|RMSD|RMSF|molecular dynamics",
}


def txt(node):
    return " ".join("".join(node.itertext()).split()) if node is not None else ""


def tables(pm, doc):
    for n, t in enumerate(doc.findall(".//table-wrap"), 1):
        header = txt(t.find(".//thead")) or txt(t.find(".//tr"))
        s = txt(t.find("caption")) + " " + header
        tags = [k for k, pattern in FLAGS.items() if re.search(pattern, s, re.I)]
        yield dict(
            pmcid=pm,
            ordinal=n,
            xml_id=t.get("id", ""),
            label=txt(t.find("label")) or t.get("id", ""),
            rows=len(t.findall(".//tr")),
            signals="|".join(tags),
            status="index_only",
        )


def sha(p):
    with Path(p).open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def emit(file, rows):
    import io

    buf = io.StringIO()
    fields = (
        list(rows[0])
        if rows
        else ["pmcid", "ordinal", "xml_id", "label", "rows", "signals", "status"]
    )
    w = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    body = buf.getvalue().encode("utf-8")
    if file.exists() and file.read_bytes() != body:
        raise ValueError("Use a new snapshot for changes: " + str(file))
    if not file.exists():
        file.write_bytes(body)


def create(run):
    cache = OUT / "cache" / run
    folder = ROOT if run == "20261218" else ROOT / run
    folder.mkdir(exist_ok=True, parents=True)
    hits = json.loads((cache / "hits.json").read_text())
    hmap = {r["pmcid"]: r for r in hits.values()}
    selection = chosen(run)
    paired = Counter(
        r["pmcid"]
        for r in csv.DictReader((ROOT.parent / "v6_chemistry/panels.tsv").open(), delimiter="\t")
    )
    papers, docs, index = [], [], []
    queries = []
    for name, q in QUERIES.items():
        d = json.loads((cache / (name + ".json")).read_text())
        assert d["query"] == q + FILTER
        queries.append(
            dict(
                topic=name,
                query=d["query"],
                max_results=100,
                sort="relevance",
                returned=len(d["hits"]),
                snapshot=run,
            )
        )
    for pm, r in sorted(selection.items()):
        if pm in hmap:
            assert r["doi"].lower() == hmap[pm]["doi"] and str(r["pmid"]) == hmap[pm]["pmid"]
        files = json.loads((cache / "checks" / (pm + ".json")).read_text())
        assert files[0]["kind"] == "article" and files[0]["url"] == r["xml_url"]
        for item in files:
            assert item["pmcid"] == pm and item["status"] == "verified"
            assert item["sha256"] == sha(item["local_file"])
            docs.append(item)
        sealed = r["topic"] == "reserve"
        table_rows = []
        article_type = ""
        if not sealed:
            doc = ET.parse(files[0]["local_file"]).getroot()
            ids = {
                x.get("pub-id-type"): x.text for x in doc.findall("./front/article-meta/article-id")
            }
            assert ids.get("doi", "").lower() == r["doi"].lower() and str(r["pmid"]) == ids.get(
                "pmid"
            ), (pm, ids)
            article_type = doc.get("article-type")
            table_rows = list(tables(pm, doc))
            index.extend(table_rows)
        status = (
            "reserved"
            if sealed
            else "paired"
            if paired[pm]
            else "md_series"
            if pm == "PMC8691620"
            else "indexed"
        )
        papers.append(
            dict(
                pmcid=pm,
                pmid=r["pmid"],
                doi=r["doi"].lower(),
                title=r["title"],
                citation=r["citation"],
                topic=r["topic"],
                topic_zh=TOPIC[r["topic"]],
                license_code=r["license_code"] or "check_article",
                partition="reserved" if sealed else "open",
                n_supplements=len(files) - 1,
                n_tables="" if sealed else len(table_rows),
                url=f"https://pmc.ncbi.nlm.nih.gov/articles/{pm}/",
                review_status=status,
                n_paired=paired[pm],
                article_type=article_type,
                discovery="PubMed" if pm in hmap else "targeted",
                version=r["version"],
                open_access=r["is_pmc_openaccess"],
                retracted=r["is_retracted"],
                metadata_url=f"https://pmc-oa-opendata.s3.amazonaws.com/metadata/{pm}.{r['version']}.json",
            )
        )
    for field in ("pmcid", "pmid", "doi", "title"):
        assert len({key(str(x[field])) for x in papers}) == len(papers), field
    assert not {i["pmcid"] for i in index} & {
        i["pmcid"] for i in papers if i["partition"] == "reserved"
    }
    if run == "20261218":
        assert len(papers) == 171 and len(docs) == 415 and sum(p["n_paired"] for p in papers) == 75
    for name, rows in [
        ("papers", papers),
        ("documents", docs),
        ("table_index", index),
        ("queries", queries),
    ]:
        emit(folder / (name + ".csv"), rows)
        print(name, len(rows))
    print(
        "Parsed",
        len(hits),
        "paired",
        sum(p["n_paired"] for p in papers),
        Counter(r["review_status"] for r in papers),
    )


if __name__ == "__main__":
    create(sys.argv[1])
