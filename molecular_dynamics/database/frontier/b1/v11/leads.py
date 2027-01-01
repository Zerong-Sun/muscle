"""Inspect public data cards and indexes, without treating download failures as zero hits."""

from pathlib import Path
import sys, re, json
from concurrent.futures import ThreadPoolExecutor
from html.parser import HTMLParser

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "v9"))
from directories import look, write

cache, out = map(Path, sys.argv[1:])
queries = {
    "iar": "https://iar.center/datasets/mdcath",
    "coarse": "https://huggingface.co/api/datasets/abpark/transferable-cg",
    "card": "https://huggingface.co/datasets/abpark/transferable-cg/raw/main/README.md",
    "dyna": "https://huggingface.co/api/datasets/DataQuests/Dyna_Repo_Inria_MDPosit_Files",
    "pdbe": "https://www.ebi.ac.uk/pdbe/api/pdb/entry/related_experiment_data/1kwg",
}


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = set()

    def handle_starttag(self, tag, attrs):
        url = dict(attrs).get("href", "")
        if tag == "a" and re.search("cath|zenodo|huggingface", url, re.I):
            self.links.add(url)


def run(k):
    row = look(cache, k, queries[k])
    if str(row["status"]) != "200":
        return row
    data = (cache / k).read_text(errors="replace")
    if k in ("coarse", "dyna"):
        doc = json.loads(data)
        names = [x["rfilename"] for x in doc["siblings"]]
        row.update(
            count=len(names),
            notes="matches="
            + " ".join(x for x in names if re.search("1kwg|O69315|MD-A009JM", x, re.I))[:230],
        )
    elif k == "iar":
        h = Links()
        h.feed(data)
        row.update(count=len(h.links), notes=" | ".join(sorted(h.links))[:600])
    else:
        row.update(count=len(re.findall("1kwgA03|O69315|MD-A009JM", data, re.I)))
    return row


with ThreadPoolExecutor(3) as pool:
    write(out / "leads.csv", list(pool.map(run, queries)))
