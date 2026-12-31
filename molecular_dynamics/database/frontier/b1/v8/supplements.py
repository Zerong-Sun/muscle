"""Try direct public files named by PMC, OpenAlex and the publisher."""

import sys
from pathlib import Path

import literature as l


def jobs():
    pmc = "https://pmc.ncbi.nlm.nih.gov/articles/"
    yield "8862438-direct", pmc + "PMC8862438/pdf/PRO-31-.pdf"
    yield (
        "8862438-wsup",
        "https://onlinelibrary.wiley.com/action/downloadSupplement?doi=10.1002%2Fpro.4264&file=pro4264-sup-0001-Supinfo.docx",
    )
    yield "8862438-wxml", "https://onlinelibrary.wiley.com/doi/full-xml/10.1002/pro.4264"
    yield "8862438-wpdf", "https://onlinelibrary.wiley.com/doi/pdf/10.1002/pro.4264"
    yield (
        "3206723-file",
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC3206723.1/NIHMS314037-supplement-Supp_Table_S1-S3.pdf",
    )
    for k, pii in [("3391139", "S0021925820434623"), ("5743082", "S0021925820327587")]:
        yield k + "-publisher", "https://www.jbc.org/article/" + pii + "/fulltext"
        yield (
            k + "-xml",
            "https://api.elsevier.com/content/article/PII:" + pii + "?httpAccept=text/xml",
        )


if __name__ == "__main__":
    l.cache = Path(sys.argv[1])
    with l.ThreadPoolExecutor(2) as pool:
        l.save(Path(sys.argv[2]), list(pool.map(l.fetch, jobs())))
