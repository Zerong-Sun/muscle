"""Independent post-build checks for the snapshot, including plot-mark colors."""

import csv
import hashlib
import json
import os
import re
from collections import Counter
from pathlib import Path

from PIL import Image

base = Path(__file__).resolve().parent
cache = Path(os.environ.get("PH_GRADIENT_CACHE", "/tmp/muscle_ph_followup/gradient"))


def read(name):
    with (base / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


rows = read("observations.csv")
assert len(rows) == 53 and len({r["record_id"] for r in rows}) == 53
old = {r["readout_id"]: r for r in read("../../ph_window_runs/C/alkaline_readouts.csv")}
previous = [r for r in rows if r["old_id"]]
new = [r for r in rows if not r["old_id"]]
assert len(previous) == 16 and all(old[r["old_id"]]["value"] == r["value"] for r in previous)
assert {r["old_id"] for r in previous if r["ph"]} == {
    k for k, v in old.items() if v["match_status"] == "new_condition_candidate"
}
assert len(new) == 37 and sum(x["quality"] == "exact" for x in new) == 30
assert sum(x["stage"] == "baseline" for x in new) == 6
assert all(not r["ph"] for r in previous if r["material"] == "BLG-B")
assert all(not x["hours"] for x in new if x["pmcid"] in ("PMC11617681", "PMC10855866"))
comp = read("comparisons.csv")
assert Counter(r["scope"] for r in comp) == {
    "single_or_incomplete": 19,
    "mixture_only": 6,
    "figure_only": 3,
}
assert not any(r["admitted"] != "0" for r in comp)
lookup = {r["record_id"]: r for r in rows}
for r in comp:
    group = [lookup[k] for k in r["record_ids"].split("|")]
    if r["matched"] == "1":
        assert len({v["ph"] for v in group}) >= 2 and all(float(v["ph"]) >= 8 for v in group)
        assert (
            len(
                {
                    tuple(
                        v[k]
                        for k in (
                            "study",
                            "material",
                            "hours",
                            "temp_c",
                            "stage",
                            "method",
                            "unit",
                            "context_id",
                            "endpoint",
                        )
                    )
                    for v in group
                }
            )
            == 1
        )
        assert all(v["quality"] == "estimate" or v["identity"] == "unknown" for v in group)
marks = read("figure_centres.csv")
im = Image.open(cache / "collagen.png").convert("RGB")
assert im.size == (3986, 2037)
for m in marks:
    x, y = int(m["x"]), int(m["y"])
    red, green, blue = im.getpixel((x, y))
    if m["color"] == "grey":
        assert 70 < green < 140 and max(red, green, blue) - min(red, green, blue) < 18
    if m["color"] == "yellow":
        assert red > 230 and 140 < green < 212 and blue < 70
    if m["color"] == "cyan":
        assert red < 70 and green > 135 and blue > 220
    v = next(
        v
        for v in new
        if v["pmcid"] == "PMC9967780"
        and v["ph"] == m["ph"]
        and abs(float(v["hours"]) * 3600 - int(m["seconds"])) < 0.1
    )
    assert abs((1830 - y) / 829 * 1200 - float(v["value"])) <= 0.501
s = (base / "README.md").read_text()
for url in re.findall(r"\]\(([^)]+)\)", s):
    if url.startswith("#"):
        assert f'id="{url[1:]}"' in s
    elif not url.startswith("https://"):
        assert (base / url).exists(), url
manifest = json.loads((base / "handoff.json").read_text())
assert all(
    hashlib.sha256((base / f).read_bytes()).hexdigest() == h for f, h in manifest["sha256"].items()
)
print("OK: source IDs, 53 records, 28 groups, 7 native marker pixels, links and handoff digests")
