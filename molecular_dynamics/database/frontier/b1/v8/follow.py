"""Check official repositories, publisher records and supplementary links."""

import sys
from pathlib import Path

import literature as l


def jobs():
    for k, doi in zip(
        l.ids,
        [
            "10.1002/prot.23129",
            "10.1074/jbc.M112.367128",
            "10.1074/jbc.M117.792598",
            "10.1002/pro.4264",
        ],
    ):
        for attr, href in [
            ("doi", "https://api.crossref.org/works/" + doi),
            ("locations", "https://api.openalex.org/works/https://doi.org/" + doi),
        ]:
            yield k + "-" + attr, href
    name = "NIHMS314037-supplement-Supp_Table_S1-S3.pdf"
    yield "3206723-table", "https://pmc.ncbi.nlm.nih.gov/articles/instance/3206723/bin/" + name
    yield "8862438-pmc", "https://pmc.ncbi.nlm.nih.gov/articles/PMC8862438/?report=classic"
    yield "8862438-pdf", "https://pmc.ncbi.nlm.nih.gov/articles/PMC8862438/pdf/PRO-31-658.pdf"
    yield "5743082-pmc", "https://pmc.ncbi.nlm.nih.gov/articles/PMC5743082/?report=classic"


if __name__ == "__main__":
    l.cache = Path(sys.argv[1])
    with l.ThreadPoolExecutor(2) as pool:
        l.save(Path(sys.argv[2]), list(pool.map(l.fetch, jobs())))
