"""Retry unavailable articles through NCBI's public BioC XML endpoint."""

from publications import ThreadPoolExecutor, requests, csv, Path, sys, save, ElementTree


def retry(k):
    url = (
        "https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_xml/" + k + "/unicode"
    )
    row = dict(pmc=k, status="", domain="", pdb="", accession="", mdcath="", url=url)
    try:
        r = requests.get(url, timeout=22)
        row["status"] = r.status_code
        if r.ok:
            tree = ElementTree.fromstring(r.content)
            txt = " ".join(n.text or "" for n in tree.iter("text")).lower()
            assert len(txt) > 1000
            row.update(
                domain=txt.count("1kwga03"),
                pdb=txt.count("1kwg"),
                accession=txt.count("o69315"),
                mdcath=txt.count("mdcath"),
            )
    except Exception as e:
        row["status"] = type(e).__name__
    return row


if __name__ == "__main__":
    out = Path(sys.argv[1])
    with (out / "fulltext.csv").open() as f:
        pmcs = [r["pmc"] for r in csv.DictReader(f) if r["status"] != "200"]
    with ThreadPoolExecutor(2) as t:
        save(out / "bioc.csv", list(t.map(retry, pmcs)))
