"""Compare deposited identifiers and file checksums for prior Zenodo versions."""

import json, time, sys
from retry import fetch, save, Path


def datasets():
    r, d = fetch(
        "https://api.openaire.eu/graph/v2/researchProducts?type=dataset&pageSize=100&search=mdCATH"
    )
    assert r["status"] == "200"
    for x in json.loads(d)["results"]:
        txt = str(x.get("descriptions")).lower()
        yield dict(
            id=x["id"],
            doi=" | ".join(p["value"] for p in x["pids"] if p["scheme"] == "doi"),
            title=x["mainTitle"],
            description=bool(x.get("descriptions")),
            domain=txt.count("1kwga03"),
            pdb=txt.count("1kwg"),
            restart=txt.count("restart"),
            url=r["url"],
            sha=r["sha"],
        )


def files():
    for record in (24499282, 24680907, 24715518, 25127131):
        r, d = fetch("https://zenodo.org/api/records/" + str(record))
        item = dict(url=r["url"], status=r["status"], parent="", name="", bytes="", checksum="")
        if r["status"] != "200":
            yield item
        else:
            j = json.loads(d)
            for f in j["files"]:
                yield {
                    **item,
                    "parent": j.get("conceptrecid"),
                    "name": f["key"],
                    "bytes": f["size"],
                    "checksum": f["checksum"],
                }
        time.sleep(2)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    save(out / "datasets.csv", datasets())
    save(out / "versions.csv", files())
