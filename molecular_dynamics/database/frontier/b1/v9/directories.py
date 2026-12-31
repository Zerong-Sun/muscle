"""Direct file index, dataset catalogue, and authorized public archive metadata."""

import hashlib
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

from archive import now, write

terms = ["1kwgA03", "1kwg", "O69315", "mdCATH"]


def look(root, key, url):
    dst = root / key
    start = now()
    result = subprocess.run(
        [
            "curl",
            "--max-time",
            "38",
            "-sSL",
            "--max-filesize",
            "15000000",
            "-o",
            str(dst),
            "-w",
            "%{http_code}",
            url,
        ],
        capture_output=True,
    )
    status = "curl" + str(result.returncode) if result.returncode else result.stdout.decode()
    data = dst.read_bytes() if dst.exists() else b""
    row = dict(
        time=start,
        query=key,
        url=url,
        status=status,
        bytes=len(data),
        sha256=hashlib.sha256(data).hexdigest(),
        count="",
        notes="",
    )
    if status == "200":
        try:
            doc = json.loads(data)
            if key.startswith(("file-", "dataset-")):
                row.update(
                    count=doc["data"]["total_count"],
                    notes=" | ".join(x["name"] for x in doc["data"]["items"])[:800],
                )
            if key.startswith("mdrepo-"):
                row.update(
                    count=len(doc) if isinstance(doc, list) else doc.get("count", ""),
                    notes=" | ".join(str(k) for k in doc.keys())[:170]
                    if isinstance(doc, dict)
                    else "",
                )
            if key.startswith("hub-"):
                row.update(
                    count=len(doc["siblings"]),
                    notes=" | ".join(
                        x["rfilename"] for x in doc["siblings"] if "1kwg" in x["rfilename"].lower()
                    ),
                )
            if key == "forks":
                row.update(count=len(doc), notes=" | ".join(x["full_name"] for x in doc))
            if key == "metadata":
                row.update(
                    count=len(doc["branches"]),
                    notes=" | ".join(x["name"] + "=" + x["targetCommit"] for x in doc["branches"])
                    + " tags="
                    + str(len(doc["tags"])),
                )
            if key.startswith("datacite-"):
                row.update(
                    count=doc["meta"]["total"], notes=" | ".join(r["id"] for r in doc["data"])
                )
        except (ValueError, KeyError, TypeError):
            row["notes"] = "unparsed"
    return row


def check(group):
    if group in ["file", "dataset"]:
        for t in terms:
            yield look(
                root,
                group + "-" + t,
                "https://dataverse.harvard.edu/api/search?"
                + urlencode(dict(q=t, type=group, per_page=25)),
            )
            time.sleep(7)
    if group == "datacite":
        for t in terms:
            yield look(
                root,
                group + "-" + t,
                "https://api.datacite.org/dois?"
                + urlencode({"query": t, "client-id": "gdcc.harvard-dv", "page[size]": 25}),
            )
            time.sleep(2)
    if group == "hub":
        for k, repo in [
            ("original", "compsciencelab/mdCATH"),
            ("backbone", "Xu-AI4Science/mdcath-backbone"),
        ]:
            yield look(root, "hub-" + k, "https://huggingface.co/api/datasets/" + repo)
        yield look(
            root, "metadata", "https://huggingface.co/api/datasets/compsciencelab/mdCATH/refs"
        )
    if group == "mdrepo":
        for t in terms:
            yield look(root, "mdrepo-" + t, "https://mdrepo.org/api/v1/simulation_list?search=" + t)
            time.sleep(2)
        for k in ["40963", "40965"]:
            yield look(root, "mdrepo-" + k, "https://mdrepo.org/api/v1/simulation_view/" + k)
        yield look(
            root, "forks", "https://api.github.com/repos/compsciencelab/mdCATH/forks?per_page=100"
        )


if __name__ == "__main__":
    root, out = map(Path, sys.argv[1:])
    with ThreadPoolExecutor(4) as pool:
        batch = list(
            pool.map(
                lambda name: list(check(name)), ["file", "datacite", "hub", "mdrepo", "dataset"]
            )
        )
    write(out / "directories.csv", [r for block in batch for r in block])
