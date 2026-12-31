"""Search public deposit metadata by domain, PDB and protein accession."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode
import requests
import csv
import json
import sys
import time
import hashlib
from datetime import datetime

queries = {
    "MDRepo": ("https://mdrepo.org/api/v1/simulation_list", "search", {}),
    "DataCite": (
        "https://api.datacite.org/dois",
        "query",
        {"page[size]": 25, "fields[dois]": "titles,url"},
    ),
    "Zenodo": ("https://zenodo.org/api/records", "q", {"size": 10}),
    "BioStudies": ("https://www.ebi.ac.uk/biostudies/api/v1/search", "query", {"pageSize": 25}),
    "Figshare": ("https://api.figshare.com/v2/articles/search", "search_for", {}),
    "Dryad": ("https://datadryad.org/api/v2/search", "q", {}),
    "OpenAlex": (
        "https://api.openalex.org/works",
        "search",
        {"per_page": 25, "select": "id,title,doi"},
    ),
    "EuropePMC": (
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
        "query",
        {"format": "json", "pageSize": 25},
    ),
    "Dataverse": (
        "https://dataverse.harvard.edu/api/search",
        "q",
        {"type": "dataset", "per_page": 25},
    ),
    "HuggingFace": ("https://huggingface.co/api/datasets", "search", {}),
}


def hits(name, v):
    if name == "MDRepo":
        return v["count"], [(r["slug"], r["short_description"]) for r in v["results"]]
    if name == "DataCite":
        return v["meta"]["total"], [
            (r["id"], r["attributes"]["titles"][0]["title"]) for r in v["data"]
        ]
    if name == "Zenodo":
        return v["hits"]["total"], [(r["id"], r["metadata"]["title"]) for r in v["hits"]["hits"]]
    if name == "BioStudies":
        return v["totalHits"], [(r["accession"], r["title"]) for r in v["hits"]]
    if name == "Figshare":
        return len(v), [(r["id"], r["title"]) for r in v]
    if name == "Dryad":
        return v["total"], [(r["identifier"], r["title"]) for r in v["_embedded"]["stash:datasets"]]
    if name == "OpenAlex":
        return v["meta"]["count"], [(r["doi"] or r["id"], r["title"]) for r in v["results"]]
    if name == "EuropePMC":
        return v["hitCount"], [
            (r.get("doi", r["id"]), r.get("title", "")) for r in v["resultList"]["result"]
        ]
    if name == "Dataverse":
        return v["data"]["total_count"], [(r["global_id"], r["name"]) for r in v["data"]["items"]]
    if name == "HuggingFace":
        return len(v), [(r["id"], r["id"]) for r in v]


def get(name):
    base, param, extra = queries[name]
    for term in ("1kwgA03", "1kwg", "O69315"):
        post = name == "Figshare"
        url = base if post else base + "?" + urlencode({param: term, **extra})
        when = datetime.now().astimezone().isoformat(timespec="seconds")
        row = dict(
            when=when,
            source=name,
            term=term,
            method="POST" if post else "GET",
            status="",
            reported="",
            inspected="",
            url=url,
        )
        found = []
        try:
            res = (
                requests.post(url, json={param: term}, timeout=20)
                if post
                else requests.get(url, timeout=20)
            )
            row["status"] = res.status_code
            if res.ok:
                count, found = hits(name, res.json())
                row.update(reported=count, inspected=len(found))
        except Exception as e:
            row["status"] = str(row["status"]) + " " + type(e).__name__
        print(name, term, row["status"], row["reported"], len(found), flush=True)
        yield (
            row,
            [
                dict(source=name, term=term, id=key, title=str(title).replace("\n", " ")[:200])
                for key, title in found
            ],
        )
        time.sleep(0.7)


def save(path, rows):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(parents=True)
    with ThreadPoolExecutor(4) as executor:
        batches = list(executor.map(lambda n: list(get(n)), queries))
    save(out / "queries.csv", [r for group in batches for r, _ in group])
    save(out / "records.csv", [v for group in batches for _, values in group for v in values])
