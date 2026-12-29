"""Optional refresh of the public comparator mappings only. No evaluator imports."""

import csv
import hashlib
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANEL = HERE.parent / "inputs/panel.csv"


def mapping(pair):
    domain, pdb = pair
    source = f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb}"
    data = subprocess.check_output(["curl", "-fsSL", "--max-time", "30", "--retry", "2", source])
    records = json.loads(data)[pdb]["UniProt"]
    accessions = sorted(
        key for key, row in records.items() if any(m["chain_id"] == "A" for m in row["mappings"])
    )
    return dict(
        domain=domain,
        pdb=pdb.upper(),
        chain="A",
        uniprot="|".join(accessions),
        source=source,
        response_sha256=hashlib.sha256(data).hexdigest(),
    )


def main(dest):
    with PANEL.open() as stream:
        pairs = [(r["domain"], r["parent"].lower()) for r in csv.DictReader(stream)]
    pairs.append(("villin", "1yrf"))
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(mapping, pairs))
    with dest.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
