"""Freeze coefficients using only the previous release, with no external assay data."""

import hashlib
import importlib.util
import json
from pathlib import Path
from statistics import mean

import numpy as np

from properties.multienvironment import ridge

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("previous", HERE.parent / "v7/replay.py")
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)


def freeze():
    groups = {}
    for m, ph, t, _, _, y in old.antibody_data()[0]:
        groups.setdefault((m, ph), []).append((t, y))
    times = np.array([sorted(v) for v in groups.values()])
    assert times.shape == (7, 2, 2) and np.all(times[:, 1, 0] == 2 * times[:, 0, 0])
    x, y = times[:, 0, 1], times[:, 1, 1]
    a, b = ridge(x[:, None], y, np.array([[0.0], [1.0]]))
    heat = old.thermal_pairs()
    predicted = []
    # A dummy held article supplies one 1-degree input. Its label is never in the fit.
    old.heat_eval(
        heat + [dict(pmcid="dummy", panel="dummy", material="dummy", delta_tm=1.0, log_ratio=0.0)],
        predicted,
    )
    slopes = {r["model"]: r["predicted"] for r in predicted if r["pmcid"] == "dummy"}
    return dict(
        protocol_sha256=hashlib.sha256((HERE / "protocol.md").read_bytes()).hexdigest(),
        training_papers=sorted({r["pmcid"] for r in heat} | {"PMC11225922"}),
        history=dict(mean=mean(y), increment=mean(y - x), intercept=a, slope=b - a),
        thermal=slopes,
    )


if __name__ == "__main__":
    print(json.dumps(freeze(), indent=2))
