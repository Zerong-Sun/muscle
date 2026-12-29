"""Post-review checks of cut detection, cost ledgers and later public B1 eligibility."""

import argparse
from pathlib import Path

import numpy as np
from c3_shared import ARCHIVE, HERE, read, rows, save_json, sha, table, timer
from c3_summary import summarize

B1 = HERE.parents[1] / "b1/v2"
DATE = "2026-12-29"
PUBLIC = {
    "external": f"external/results/{DATE}/B1-EXT-01/summary.csv",
    "local": f"local/results/{DATE}/B1-LOC-01/summary.csv",
    "transfer": f"transfer/results/{DATE}/B1-transfer-001/starts.csv",
    "replicas": f"replicas/results/{DATE}/01-tail/decisions.csv",
    "intake": f"intake/results/{DATE}/01-v1-replay/run.json",
}


def eligibility(out):
    data = []
    for kind, path in PUBLIC.items():
        source = B1 / path
        if kind == "intake":
            meta = read(source)
            if meta["release"] is not False or meta["additional_runs"] != 0:
                raise ValueError("intake release changed")
            count = meta["additional_runs"]
            why = "no_new_run"
        else:
            pool = rows(source)
            count = len(pool)
            if not count:
                raise ValueError("empty evidence")
            if kind in ("external", "local", "replicas"):
                if not all(x["decision"] == "continuous_only" for x in pool):
                    raise ValueError("status changed")
            if kind in ("transfer", "replicas"):
                if not all(x["valid_time"] == "False" for x in pool):
                    raise ValueError("timing review required")
            why = "time_withheld" if kind == "transfer" else "continuous_only"
        data.append(
            dict(source=path, sha256=sha(source), count=count, reason=why, c3_time_eligible=False)
        )
    table(out / "b1_increment.csv", data)


def cuts(out):
    records = []
    for study in [ARCHIVE, ARCHIVE.parent / "dose-003"]:
        for key, info in read(study / "mapping.json").items():
            if info["world"] != "memory_weak" or info["variant"] not in ("n1536", "n6144"):
                continue
            with np.load(study / "forecasts" / f"{key}.npz") as y:
                for state in range(3):
                    segment = y["cuts"][8 * state : 8 * (state + 1)]
                    if np.ptp(segment) != 0:
                        raise ValueError("ambiguous state estimate")
                    actual = info["cuts"][8 * state]
                    estimate = segment[0]
                    records.append(
                        dict(
                            study=study.name,
                            id=key,
                            variant=info["variant"],
                            repeat=info["repeat"],
                            state=state,
                            truth=actual,
                            detected=estimate > 0,
                            estimate=estimate or None,
                            absolute_error=abs(estimate - actual) if estimate else None,
                        )
                    )
    table(out / "weak_cuts.csv", records)


def ledger(out):
    summary = []
    for name in ("dev-003", "c3-003", "dose-003", "handoff-003", "flux-003", "audit-003"):
        folder = ARCHIVE.parent / name
        for f in sorted(folder.glob("*costs.csv")):
            data = rows(f)
            summary.append(
                dict(
                    study=name,
                    log=f.name,
                    count=len(data),
                    sha256=sha(f),
                    failures=sum(x["status"] not in ("ok", "verified_withheld") for x in data),
                    **{
                        k: sum(float(x[k]) for x in data)
                        for k in ("wall_seconds", "process_s", "gpu_hours")
                    },
                )
            )
    table(out / "ledgers.csv", summary)


def build(out):
    out.mkdir(exist_ok=False, parents=True)
    with timer(out, "supplement"):
        eligibility(out)
        cuts(out)
        ledger(out)
        summarize(out / "paired", ARCHIVE.parent / "dose-003")
        save_json(
            out / "inputs.json",
            {
                p.name: sha(p)
                for p in (Path(__file__), HERE / "c3_summary.py", ARCHIVE / "manifest.json")
            },
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    build(parser.parse_args().output)
