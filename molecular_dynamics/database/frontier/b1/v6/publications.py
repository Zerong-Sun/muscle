"""Check the full-text identifier context without archiving copyrighted prose."""

from pathlib import Path
import re, sys, csv
from xml.etree import ElementTree
import requests
from concurrent.futures import ThreadPoolExecutor
from search import save


def inspect(k):
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{k}/fullTextXML"
    row = dict(pmc=k, status="", domain="", pdb="", accession="", mdcath="", url=url)
    try:
        r = requests.get(url, timeout=30)
        row["status"] = r.status_code
        if r.ok:
            s = " ".join(ElementTree.fromstring(r.content).itertext()).lower()
            row.update(
                domain=s.count("1kwga03"),
                pdb=s.count("1kwg"),
                accession=s.count("o69315"),
                mdcath=s.count("mdcath"),
            )
    except Exception as e:
        row["status"] = type(e).__name__
    return row


if __name__ == "__main__":
    out = Path(sys.argv[1])
    with (out / "records.csv").open() as f:
        pmcs = sorted(
            {
                r["id"].split("-")[-1].upper()[1:]
                for r in csv.DictReader(f)
                if r["source"] == "BioStudies" and r["id"].startswith("S-EPMC")
            }
        )
    assert len(pmcs) == 16
    with ThreadPoolExecutor(3) as t:
        save(out / "fulltext.csv", list(t.map(inspect, pmcs)))
