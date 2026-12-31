"""Retry public catalog searches and trace cross-references, with explicit failures."""

from search import hits, save
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from datetime import datetime
import requests, sys

queries = [
    (
        "OpenAlex",
        "1kwg",
        "https://api.openalex.org/works?search=1kwg&per_page=100&select=id,title,doi",
    ),
    ("DataCite", "1kwgA03", "https://api.datacite.org/dois?query=1kwgA03"),
    ("DataCite", "1kwg", "https://api.datacite.org/dois?query=1kwg&page%5Bsize%5D=10"),
    ("Dataverse", "1kwgA03", "https://dataverse.harvard.edu/api/search?q=1kwgA03"),
    ("Dataverse", "1kwg", "https://dataverse.harvard.edu/api/search?q=1kwg"),
    ("Dataverse", "O69315", "https://dataverse.harvard.edu/api/search?q=O69315"),
    ("MDRepo", "O69315", "https://mdrepo.org/api/v1/simulation_list?search=O69315"),
]


def collect(t):
    name, term, url = t
    row = dict(
        when=datetime.now().astimezone().isoformat(timespec="seconds"),
        source=name,
        term=term,
        status="",
        reported="",
        inspected="",
        url=url,
    )
    records = []
    try:
        r = requests.get(url, timeout=50)
        row["status"] = r.status_code
        if r.ok:
            count, items = hits(name, r.json())
            row.update(reported=count, inspected=len(items))
            records = [
                dict(source=name, term=term, id=i, title=str(s)[:200].replace("\n", " "))
                for i, s in items
            ]
    except Exception as e:
        row["status"] = type(e).__name__
    print(name, term, row["status"], row["reported"], flush=True)
    return row, records


if __name__ == "__main__":
    out = Path(sys.argv[1])
    with ThreadPoolExecutor(3) as workers:
        batches = list(workers.map(collect, queries))
    save(out / "retry.csv", [r for r, _ in batches])
    save(out / "additional.csv", [v for _, records in batches for v in records])
