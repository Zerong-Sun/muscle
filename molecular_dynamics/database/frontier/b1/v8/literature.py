"""Fetch public articles and supplementary manifests, retaining only audit data."""

import csv
import hashlib
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

ids = ["3206723", "3391139", "5743082", "8862438"]


def fetch(job):
    key, url = job
    path = cache / key
    t = datetime.now().astimezone().isoformat(timespec="seconds")
    a = subprocess.run(
        [
            "curl",
            "-sSL",
            "--max-time",
            "35",
            "--max-filesize",
            "35000000",
            "-o",
            str(path),
            "-w",
            "%{http_code}",
            url,
        ],
        capture_output=True,
    )
    d = path.read_bytes() if path.exists() else b""
    return dict(
        file=key,
        time=t,
        url=url,
        status=a.stdout.decode() if a.returncode == 0 else "curl" + str(a.returncode),
        bytes=len(d),
        sha=hashlib.sha256(d).hexdigest(),
        challenge=b"Checking your browser" in d or b"reCAPTCHA" in d[:6000],
    )


def save(p, rows):
    with open(p, "x") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def jobs():
    for k in ids:
        p = "PMC" + k
        for label, url in [
            ("epmc", "https://europepmc.org/articles/" + p),
            (
                "supp",
                "https://www.ebi.ac.uk/europepmc/webservices/rest/"
                + p
                + "/supplementaryFiles?includeInlineImage=false",
            ),
            ("full", "https://pmc.ncbi.nlm.nih.gov/articles/" + p + "/"),
            (
                "efetch",
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id="
                + k
                + "&retmode=xml",
            ),
            ("pdf", "https://europepmc.org/articles/" + p + "?pdf=render"),
        ]:
            yield k + "-" + label, url
    yield (
        "3206723-cloud",
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC3206723.1/PMC3206723.1.xml?md5=113461d48fbe560fc82616a2c36d5548",
    )
    yield (
        "5743082-dtu",
        "https://backend.orbit.dtu.dk/ws/portalfiles/portal/140386872/J._Biol._Chem._2017_Viborg_jbc.M117.792598.pdf",
    )
    yield "8862438-wiley", "https://onlinelibrary.wiley.com/doi/full/10.1002/pro.4264"


if __name__ == "__main__":
    cache = Path(sys.argv[1])
    cache.mkdir(exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        save(Path(sys.argv[2]), list(pool.map(fetch, jobs())))
