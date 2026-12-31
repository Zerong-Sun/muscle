"""Reconcile the downloaded reference, MDRepo records and all source receipts."""

import csv
import json
from pathlib import Path

root = Path(__file__).parent
d = root / "results/2027-01-01"


def read(key):
    with (d / (key + ".csv")).open() as f:
        return list(csv.DictReader(f))


r = json.loads((d / "replay/run.json").read_text())
assert r["old_frames_checked"] == 11140 and r["additional_runs"] == 0 and not r["release"]
assert {k["temperature_K"] for k in r["results"]} == {320, 348} and all(
    not k["passes_all"] for k in r["results"]
)
for f in (d / "replay").glob("*.csv"):
    assert f.read_bytes() == (root / "../v4/results/2026-12-31/01-raw" / f.name).read_bytes()
assert len(list((d / "replay").glob("*.csv"))) == 6
assert (
    read("hub")[1]["sha256"]
    == r["reference_sha256"]
    == json.loads((d / "structure.json").read_text())["sha256"]
)
assert len(read("inventory")) == 25 and len(read("restart")) == 10
assert all(x["periodic_lt2A"] == "195" for x in read("restart"))
assert len(read("history")) == 9 and all(
    r["status"] == "ok" and not r["matches"] for r in read("history")
)
assert {
    r["url"].split("repos/")[1].split("/git/")[0]
    for r in read("forks")
    if r["scope"] == "fork_tree"
} == {r["url"].split("github.com/")[1][:-4] for r in read("history")[1:]}
assert (
    len(read("files")) == 40 and sum(x["h5_field"] == "pdbProteinAtoms" for x in read("files")) == 2
)
assert all("mdcath_dataset_1kwgA03.h5" in x["source"] for x in read("files"))
print(
    "Verified all six replay tables, 25 replicas, both restart checks, nine histories and 40 linked records"
)
