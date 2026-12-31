"""Public search and linked-file inventory. Distinguish absent records from network failure."""

import json
import time
from urllib.parse import urlencode

import literature
from literature import Path, ThreadPoolExecutor, fetch, ids, save, sys


def items(provider):
    for term in ("1kwgA03", "1kwg", "O69315", "mdCATH"):
        url = {
            "harvard": "https://dataverse.harvard.edu/api/search?q="
            + term
            + "&type=file&per_page=50",
            "europe": "https://www.ebi.ac.uk/ena/portal/api/search?"
            + urlencode(dict(result="study", query='study_title="*' + term + '*"', format="json")),
            "datacite": "https://api.datacite.org/dois?"
            + urlencode(
                {
                    "query": '"' + term + '"',
                    "resource-type-id": "dataset",
                    "page[size]": 100,
                    "fields[dois]": "titles,url",
                }
            ),
            "zenodo": "https://zenodo.org/api/records?"
            + urlencode({"q": 'files.key:"' + term + '"', "size": 25}),
            "ebi": "https://www.ebi.ac.uk/biostudies/api/v1/search?query=" + term + "&pageSize=100",
        }[provider]
        name = provider + "-" + term
        r = fetch((name, url))
        result = dict(**r, n="", matches="")
        if r["status"] == "200":
            try:
                d = json.loads((literature.cache / name).read_bytes())
                if provider == "harvard":
                    n = d["data"]["total_count"]
                    entries = [x["name"] for x in d["data"]["items"]]
                if provider == "europe":
                    n = len(d)
                    entries = [x.get("accession", "") for x in d]
                if provider == "datacite":
                    n = d["meta"]["total"]
                    entries = [x["id"] for x in d["data"]]
                if provider == "zenodo":
                    n = d["hits"]["total"]
                    entries = [str(x["id"]) for x in d["hits"]["hits"]]
                if provider == "ebi":
                    n = d["totalHits"]
                    entries = [x["accession"] for x in d["hits"]]
                result.update(n=n, matches=" | ".join(entries)[:2800])
            except (KeyError, ValueError, TypeError):
                result["matches"] = "unparsed"
        yield result
        time.sleep(3)


def assets():
    for k in ids:
        name = k + "-biostudies"
        row = fetch((name, "https://www.ebi.ac.uk/biostudies/api/v1/studies/S-EPMC" + k))
        result = dict(**row, count="", files="")
        if row["status"] == "200":
            obj = json.loads((literature.cache / name).read_bytes())

            def filenames(o):
                if isinstance(o, list):
                    for x in o:
                        yield from filenames(x)
                elif isinstance(o, dict):
                    if "path" in o:
                        yield o["path"]
                    for x in o.values():
                        yield from filenames(x)

            names = list(filenames(obj["section"]))
            result.update(count=len(names), files=" | ".join(names))
        yield result
        time.sleep(1)


if __name__ == "__main__":
    literature.cache = Path(sys.argv[1])
    out = Path(sys.argv[2])
    providers = ["harvard", "datacite", "zenodo", "ebi", "europe"]
    with ThreadPoolExecutor(6) as pool:
        jobs = [
            pool.submit(lambda k: save(out / (k + ".csv"), list(items(k))), k) for k in providers
        ]
        save(out / "assets.csv", list(assets()))
        for j in jobs:
            j.result()
