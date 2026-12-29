"""A-only radial participation of the whitened internal-coordinate response."""

# ruff: noqa: E402
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT.parent / "v1"), str(ROOT)]
from model import Geometry
from radial.generator import proposals


def info(g):
    result = []

    def record(frame, event, arg):
        if event == "return" and frame.f_code is proposals.__code__:
            vals = frame.f_locals
            basis = vals["basis"]
            mat = basis @ basis.T
            power = np.linalg.eigvalsh(mat)
            d = vals["principal"] @ basis
            result.append(
                dict(
                    size=vals["size"],
                    max_power=power[-1] / power.sum(),
                    radial_power=(d @ d) / (vals["principal"] @ vals["principal"]) / power.sum(),
                    gap=vals["weak"],
                )
            )

    sys.setprofile(record)
    try:
        proposals(g, np.random.default_rng(0))
    finally:
        sys.setprofile(None)
    return result[0]


def report():
    for folder in ("v1/panel", "v1/midrange", "v2/heldout"):
        for p in sorted((ROOT.parent / folder / "public").glob("*.npy")):
            yield dict(case=p.stem, **info(Geometry(np.load(p))))


if __name__ == "__main__":
    rows = list(report())
    w = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
