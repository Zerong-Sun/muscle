"""The live OpenAIRE OpenAPI schema specifies Graph v2."""

import json, sys, time
from retry import fetch, save, terms, Path


def graph():
    for q in terms:
        r, d = fetch(
            "https://api.openaire.eu/graph/v2/researchProducts?type=dataset&pageSize=100&search="
            + q
        )
        if r["status"] == "200":
            data = json.loads(d)
            r["n"] = data["header"]["numFound"]
            r["title"] = " | ".join(
                str(x.get("mainTitle")) + " " + x["id"] for x in data["results"]
            )
        yield r
        time.sleep(1)


if __name__ == "__main__":
    save(Path(sys.argv[1]) / "graph.csv", graph())
