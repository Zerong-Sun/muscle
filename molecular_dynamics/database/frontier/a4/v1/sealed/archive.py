"""Download two general-purpose RCSB catalogs. No key, private files or query IDs."""

import json
import subprocess
import sys
from datetime import date
from pathlib import Path
from urllib.parse import quote

CUTOFF = date(2002, 12, 31)
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query?json="
CURRENT = "https://data.rcsb.org/rest/v1/holdings/current/entry_ids"


def fetch(url):
    result = subprocess.check_output(["curl", "-fsSL", "--max-time", "60", "--retry", "2", url])
    return json.loads(result)


def catalogs():
    query = dict(
        query=dict(
            type="terminal",
            service="text",
            parameters=dict(
                attribute="rcsb_accession_info.initial_release_date",
                operator="less_or_equal",
                value=CUTOFF.isoformat(),
            ),
        ),
        request_options=dict(return_all_hits=True),
        return_type="entry",
    )
    response = fetch(SEARCH + quote(json.dumps(query, separators=(",", ":"))))
    early = sorted({row["identifier"].upper() for row in response["result_set"]})
    current = sorted(set(x.upper() for x in fetch(CURRENT)))
    if not (
        len(early) == response["total_count"]
        and 0 < len(early) < len(current)
        and set(early) <= set(current)
    ):
        raise ValueError("catalogs not complete or inconsistent")
    return {"early": early, "current": current}


def main(folder):
    folder.mkdir(parents=True, mode=0o700, exist_ok=True)
    catalogs_by_name = catalogs()
    for name, ids in catalogs_by_name.items():
        with (folder / (name + ".txt")).open("x") as out:
            out.write("\n".join(ids) + "\n")
        print(name, len(ids))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
