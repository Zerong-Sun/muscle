"""Project the frozen B3 release into separate development, replay and judge tables."""

from pathlib import Path
import csv, subprocess

here = Path(__file__).resolve().parent
src = "molecular_dynamics/database/frontier/b3/v4/results/2026-12-30/combined/discoveries.csv"
data = subprocess.check_output(
    ["git", "show", "f30e52c57de2d7e183c1aa388b97748c01fa4143:" + src], text=True
)
rows = list(csv.DictReader(data.splitlines()))
for name, extra in [
    ("dev", "confirmed alert"),
    ("replay", "panel both_pass exposure_steps cpu_s wall_s"),
    ("judge", "kind confirmed alert"),
]:
    with (here / (name + ".csv")).open("x") as f:
        w = csv.DictWriter(
            f,
            fieldnames=("case method arm seed " + extra).split(),
            extrasaction="ignore",
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(
            r
            for r in rows
            if (r["split"] == "development") == (name == "dev")
            and r["method"] in ("selective", "shear")
        )
