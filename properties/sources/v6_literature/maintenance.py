"""Check publication status by release or recover missing source files from pinned URLs."""

import argparse
import csv
import hashlib
import json
import os
import re
import tempfile
from pathlib import Path
from urllib.parse import urlsplit

import requests
from acquire import OUT, ROOT
from search import pmc


def rows(file):
    with file.open(encoding="utf8") as fp:
        yield from csv.DictReader(fp)


def batches():
    return [ROOT] + sorted(
        p
        for p in ROOT.iterdir()
        if p.is_dir() and re.fullmatch(r"\d{8}", p.name) and (p / "papers.csv").exists()
    )


def restore(row):
    target = Path(row["local_file"])
    url = row["url"]
    origin = urlsplit(url)
    if (
        origin.scheme != "https"
        or origin.netloc not in {"pmc-oa-opendata.s3.amazonaws.com", "ars.els-cdn.com"}
        or not target.resolve().is_relative_to(OUT.resolve())
    ):
        raise ValueError("Unexpected manifest path or origin")

    def matches(file):
        with file.open("rb") as fp:
            return (
                file.stat().st_size == int(row["size"])
                and hashlib.file_digest(fp, "sha256").hexdigest() == row["sha256"]
            )

    if target.exists():
        if not matches(target):
            raise ValueError(f"Local content changed {target}")
        return 0
    target.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as folder:
        tmp = Path(folder) / "pending"
        with requests.get(url, stream=True, allow_redirects=False, timeout=(10, 60)) as response:
            response.raise_for_status()
            with tmp.open("xb") as fp:
                for chunk in response.iter_content(65536):
                    fp.write(chunk)
                    if fp.tell() > int(row["size"]):
                        raise ValueError(target)
        if not matches(tmp):
            raise ValueError(f"Upstream content changed {url}")
        os.link(tmp, target)
    return 1


def review(run, refresh=False):
    if not re.fullmatch(r"\d{8}", run):
        raise ValueError(run)
    records = {r["pmcid"]: r for d in batches() for r in rows(d / "papers.csv")}
    folder = OUT / "cache" / run / "metadata"
    if refresh:
        pmc(folder, records)
    issues = []
    for ident, old in records.items():
        file = folder / (ident + ".json")
        available = json.loads(file.read_text())["records"] if file.is_file() else []
        current = max(available, key=lambda r: int(r["version"]), default={})
        if (
            str(current.get("version")) != old["version"]
            or current.get("is_retracted") is not False
            or not current.get("is_pmc_openaccess")
            or (current.get("doi") or "").lower() != old["doi"]
            or (current.get("license_code") or "check_article") != old["license_code"]
        ):
            issues.append(ident)
    print(f"Publication status checked {len(records)}. Review required {len(issues)}.")
    if issues:
        raise SystemExit(", ".join(issues))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("action", choices=["restore", "review", "refresh"])
    cli.add_argument("--snapshot", default="20261218")
    options = cli.parse_args()
    if options.action == "restore":
        paths = [d / "documents.csv" for d in batches()] + [ROOT / "extras.csv"]
        print("Files restored", sum(restore(row) for f in paths for row in rows(f)))
    else:
        review(options.snapshot, options.action == "refresh")
