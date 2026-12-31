"""Check attachments on linked mdCATH articles and retry unanswered deposit queries."""

import csv
import json
import sys
import time
from pathlib import Path

import deposits
import literature as lib
from deposits import assets

if __name__ == "__main__":
    lib.cache = Path(sys.argv[1])
    out = Path(sys.argv[2])
    with (out / "ebi.csv").open() as f:
        ids = next(r for r in csv.DictReader(f) if r["file"] == "ebi-mdCATH")["matches"].split(
            " | "
        )
    deposits.ids = [x.split("PMC")[1] for x in ids]
    lib.save(out / "linked.csv", list(assets()))
    rows = []
    for key in ["1kwgA03", "mdCATH"]:
        r = lib.fetch(
            (
                "retry-" + key,
                "https://zenodo.org/api/records?q=files.key%3A%22" + key + "%22&size=10",
            )
        )
        r.update(n="", matches="")
        if r["status"] == "200":
            obj = json.loads((lib.cache / r["file"]).read_bytes())
            r.update(
                n=obj["hits"]["total"],
                matches=" | ".join(str(x["id"]) for x in obj["hits"]["hits"]),
            )
        rows.append(r)
        time.sleep(4)
    lib.save(out / "retry.csv", rows)
