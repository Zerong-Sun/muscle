"""Extract minimal public evidence from downloaded metadata. Never count mirror entries twice."""

import csv
import json
import sys
from pathlib import Path


def save(file, rows):
    with file.open("x", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def records(src, out):
    d = json.loads((src / "search=1kwgA03.json").read_text())
    rows = []
    for rec in d["results"]:
        t = int(rec["short_description"].split(" at ")[1].split()[0])
        if t not in (320, 348):
            continue
        row = json.loads((src / f"{rec['id']}.json").read_text())
        assert "1kwgA03" in row["description"] and "799 solute" in row["description"]
        url = next(
            v["url"] for v in row["external_links"] if "mdcath_dataset_1kwgA03.h5" in v["url"]
        )
        rows.append(
            dict(
                K=t,
                id=row["slug"],
                replicas=row["num_replicates"],
                source=url,
                record="https://mdrepo.org/explore/" + row["slug"],
                files=" ".join(v["filename"] for v in row["uploaded_files"]),
                new=0,
            )
        )
    assert len(rows) == 2
    save(out / "mdrepo.csv", sorted(rows, key=lambda r: r["K"]))
    papers = json.loads((src / "docs.json").read_text())
    save(
        out / "datacite.csv",
        [
            dict(
                doi="https://doi.org/" + x["id"],
                title=x["attributes"]["titles"][0]["title"],
                url=x["attributes"]["url"],
            )
            for x in papers["data"]
        ],
    )
    ids = json.loads((src / "datacite-1kwgA03.json").read_text())
    pmc = json.loads((src / "epmc-1kwgA03.json").read_text())
    print("Exact domain metadata query", ids["meta"]["total"], pmc["hitCount"])


if __name__ == "__main__":
    records(Path(sys.argv[1]), Path(sys.argv[2]))
