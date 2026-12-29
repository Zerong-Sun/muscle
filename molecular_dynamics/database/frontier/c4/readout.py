"""Read only accepted synthetic estimates. Never extrapolate or treat diagnostics as labels."""

import argparse
import json
from pathlib import Path

import numpy as np

from .v1.model import CFG, process
from .v1.predict import check_freeze, digest
from .v1.run import ARCHIVE, checksums, rows
from .v2.recheck import OUTPUT
from .v2.supplement import RESULT, check_predictions


def checked(folder: Path):
    if checksums(folder) != json.loads((folder / "manifest.json").read_text())["sha256"]:
        raise ValueError(f"archive checksum mismatch in {folder.name}")


def readout(system, method, index, direction=0):
    denied = dict(q=None, m=None, unit=None, decision="withhold")
    if system not in CFG["systems"]:
        return dict(**denied, reason="no_validated_boundaries_or_dynamics")
    labels, _, _ = process(system)
    matches = np.flatnonzero((labels.index == index) & (labels.direction == direction))
    if len(matches) != 1:
        return dict(**denied, reason="unobserved_position_or_direction")
    check_freeze(ARCHIVE)
    checked(ARCHIVE)
    if method == "targeted" and system == "triple":
        checked(OUTPUT)
        checked(RESULT)
        check_predictions(RESULT)
        parent = json.loads((OUTPUT / "inputs.json").read_text())["parent_manifest"]
        if parent != digest(RESULT / "manifest.json"):
            raise ValueError("follow-up inputs changed")
        evidence = next(r for r in rows(OUTPUT / "validation.csv") if r["arm"] == method)
        folder, prefix, accepted = RESULT, "targeted_", "support_targeting"
        run = OUTPUT.name
    elif method in labels.methods:
        evidence = next(
            r
            for r in rows(ARCHIVE / "validation.csv")
            if r["system"] == system and r["method"] == method
        )
        folder, prefix, accepted = ARCHIVE, f"{system}_{method}_", "pass"
        run = folder.name
    else:
        return dict(**denied, reason="method_not_validated")
    if evidence["decision"] != accepted or evidence["failures"]:
        return dict(**denied, reason=evidence["failures"], run=run)
    with np.load(folder / "operator.npz", allow_pickle=False) as z:
        q, m = (float(z[prefix + k][:, matches[0]].mean()) for k in ("q", "m"))
    return dict(
        run=run,
        decision="synthetic_only",
        system=system,
        method=method,
        index=index,
        direction=direction,
        q=q,
        m=m,
        unit="tick" if system == "persistent" else "model_time",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("system")
    parser.add_argument("method")
    parser.add_argument("index", type=int)
    parser.add_argument("--direction", type=int, default=0, choices=[-1, 0, 1])
    print(json.dumps(readout(**vars(parser.parse_args())), allow_nan=False))
