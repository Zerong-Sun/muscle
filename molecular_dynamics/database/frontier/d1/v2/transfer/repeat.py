"""Compare identical run specifications without interpreting the replay as new seeds."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ...v1 import panel
from . import audit, score
from .predict import HERE

FIRST = HERE / "runs/2026-12-29-D1-E02"
SECOND = HERE / "runs/2026-12-29-D1-E03"


def compare(dest):
    rows = []
    for r in panel.read(FIRST / "input/split.csv"):
        domain = r["domain"]
        for op in ["prep", "320_1", "320_2", "348_1", "348_2"]:
            rel = f"{domain}/{op}.npz"
            with np.load(FIRST / rel) as a, np.load(SECOND / rel) as b:

                def ca(f, op=op):
                    return f["x0"][f["ca"]] if op == "prep" else f["xyz"]

                delta = ca(b) - ca(a)
            rows.append(
                dict(
                    domain=domain,
                    op=op,
                    ca_root_mean_square_nm=np.sqrt((delta**2).sum(-1).mean()),
                    largest_ca_difference_nm=np.linalg.norm(delta, axis=-1).max(),
                    same_bytes=int(panel.sha(FIRST / rel) == panel.sha(SECOND / rel)),
                )
            )
    panel.table(dest / "drift.csv", rows)
    for label in ("fit/weights.npz", "sequence/predictions.npz", "long/heldout.npz"):
        panel.check(SECOND, {label: panel.sha(FIRST / label)})
    diff = []
    for stage in ("E02", "E03"):
        folder = FIRST if stage == "E02" else SECOND
        for r in panel.read(folder / "audit/crossed.csv"):
            if r["axis"] in ("family", "topology") and r["temperature_K"] != "320":
                continue
            diff.append(dict(run=stage, **r))
    panel.table(dest / "contrasts.csv", diff)


def verify():
    import json

    for run in (FIRST, SECOND):
        panel.check(run / "results", json.loads((run / "receipt.json").read_text())["files"])
    with TemporaryDirectory() as td:
        dest = Path(td)
        compare(dest)
        audit.audit(SECOND, dest / "repeat")
        for name in ("drift.csv", "contrasts.csv"):
            panel.check(dest, {name: panel.sha(SECOND / name)})
        for name in ("crossed.csv", "long_domains.csv"):
            panel.check(dest / "repeat", {name: panel.sha(SECOND / "audit" / name)})
        score.summary(SECOND, dest / "scores")
        panel.check(dest / "scores", json.loads((SECOND / "receipt.json").read_text())["files"])
    print(
        "E03 re-scored. Identical seed schedule, independently regenerated reference coordinates."
    )


if __name__ == "__main__":
    if not (SECOND / "drift.csv").exists():
        compare(SECOND)
    else:
        verify()
