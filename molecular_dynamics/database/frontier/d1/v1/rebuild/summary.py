"""Read the archived D1 replay. Emit topology-balanced errors and raw diagnostic counts."""

import csv
import json
import sys
from hashlib import sha256
from pathlib import Path
from statistics import mean, median

from .replay import COUNT, DOMAINS, GROUPS, HERE, STAGES, frozen

METRICS = ("native_mae", "near_new_mae", "rmsf_mae_nm", "rg_mae_nm")


def rows(path, sha):
    if sha256(path.read_bytes()).hexdigest() != sha:
        raise ValueError(f"checksum mismatch: {path}")
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def summarize(out):
    info = json.loads((out / "manifest.json").read_text())
    run = HERE.parent / "runs" / info["run"]
    if frozen(run)[1] != info["frozen_predictions_sha256"]:
        raise ValueError("Mismatch with D1 prediction manifest")
    files = json.loads((run / "freeze.json").read_text())["files"]
    split = (run / "split.json").read_bytes()
    if sha256(split).hexdigest() != files["split.json"]:
        raise ValueError("Invalid split file")
    folds = [f["test"] for f in json.loads(split).values()]
    scores = rows(out / "scores.csv", info["files"]["scores.csv"])
    stages = rows(out / "stages.csv", info["files"]["stages.csv"])
    for g in GROUPS:
        for s in STAGES:
            x = {r["domain"]: r for r in scores if r["group"] == g and r["stage"] == s}
            y = [r for r in stages if r["group"] == g and r["stage"] == s]
            if set(x) != set(DOMAINS) or len(y) != COUNT * len(DOMAINS):
                raise ValueError("Incomplete domain or frame counts")
            record = dict(group=g, stage=s)
            y = [r for r in y if r["status"] == "ok"]
            record["completed"] = len(y)
            record["complete_domains"] = sum(row["status"] == "ok" for row in x.values())
            for key in METRICS:
                record[key] = (
                    mean(mean(float(x[d][key]) for d in fold) for fold in folds)
                    if record["complete_domains"] == len(DOMAINS)
                    else ""
                )
            record["passes"] = sum(int(row["pass_all"] or 0) for row in x.values())
            record["ca_valid"] = sum(int(row["ca_valid"]) for row in y)
            if s != "ca":
                record["alerts"] = sum(int(row["geometry_alert"]) for row in y)
                record["max_bond_abs_nm"] = max(float(r["heavy_bond_max_abs_nm"]) for r in y)
                record["min_heavy_nm"] = min(float(r["nonbonded_heavy_min_nm"]) for r in y)
                record["median_ca_rmsd_nm"] = median(float(r["ca_rmsd_to_pred_nm"]) for r in y)
            yield record


if __name__ == "__main__":
    records = list(summarize(Path(sys.argv[1]).resolve()))
    writer = csv.DictWriter(sys.stdout, records[-1], lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
