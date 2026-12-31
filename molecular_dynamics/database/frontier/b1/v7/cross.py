"""Use Europe PMC's literature index and independent deposit services."""

import json, sys, time
from retry import fetch, records, old, save, Path, urlencode, terms, ThreadPoolExecutor


def lookup(q):
    return "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urlencode(
        dict(query=q, format="json", pageSize=50)
    )


def literature():
    pmcs = [r["pmc"] for r in records(old / "bioc.csv") if r["status"] != "200"]
    base = "(" + " OR ".join("PMCID:" + k for k in pmcs) + ")"
    for term in ["", *terms, '"molecular dynamics"']:
        r, d = fetch(lookup(base + (" AND " + term if term else "")))
        if r["status"] == "200":
            data = json.loads(d)
            r["n"] = data["hitCount"]
            xs = data["resultList"]["result"]
            r["title"] = " | ".join(
                x.get("pmcid", "")
                if term
                else " ".join(
                    [x.get("pmcid", ""), x.get("pubYear", ""), x.get("doi", ""), x.get("title", "")]
                )
                for x in xs
            )
        yield r
        time.sleep(1)


def search():
    for url in [
        "https://api.datacite.org/clients/gdcc.harvard-dv",
        "https://api.datacite.org/dois?prefix=10.7910&page%5Bsize%5D=1",
        "https://api.datacite.org/dois?client-id=gdcc.harvard-dv&page%5Bsize%5D=1",
    ]:
        r, d = fetch(url)
        if r["status"] == "200":
            j = json.loads(d)
            if "clients" in url:
                r["title"] = j["data"]["attributes"]["name"]
            else:
                r["n"] = j["meta"]["total"]
                r["title"] = ",".join(x["relationships"]["client"]["data"]["id"] for x in j["data"])
        yield r


def other(provider):
    for t in terms:
        url = {
            "openAIRE": "https://api.openaire.eu/search/datasets?format=json&keywords=" + t,
            "ebi": "https://www.ebi.ac.uk/biostudies/api/v1/search?query=" + t,
            "datacite": "https://api.datacite.org/dois?prefix=10.7910&query=" + t,
            "dataverse": "https://dataverse.nl/api/search?q=" + t + "&type=dataset",
            "huggingface": "https://huggingface.co/api/datasets?search=" + t,
        }[provider]
        r, d = fetch(url)
        if r["status"] == "200":
            try:
                j = json.loads(d)
                if provider == "openAIRE":
                    r["n"] = j["response"]["header"]["total"]["$"]
                    items = j["response"]["results"] or {}
                    r["title"] = " ".join(
                        str(item["metadata"]["oaf:entity"]["oaf:result"]["title"])[:120]
                        for item in items.get("result", [])
                    )
                elif provider == "dataverse":
                    r["n"] = j["data"]["total_count"]
                    r["title"] = " | ".join(x["name"] for x in j["data"]["items"])
                elif provider == "datacite":
                    r["n"] = j["meta"]["total"]
                    r["title"] = " | ".join(x["id"] for x in j["data"])
                elif provider == "huggingface":
                    r["n"] = len(j)
                    r["title"] = " | ".join(x["id"] for x in j)
                else:
                    r["n"] = j["totalHits"]
                    r["title"] = " | ".join(x["accession"] for x in j["hits"])
            except (ValueError, TypeError, KeyError) as e:
                r["status"] = type(e).__name__
        yield r
        time.sleep(1)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    tasks = {
        "literature": literature(),
        "check": search(),
        **{k: other(k) for k in ["datacite", "openAIRE", "dataverse", "huggingface"]},
    }
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(lambda k: save(out / (k + ".csv"), tasks[k]), tasks))
