"""Freeze all search code before releasing any test evaluations."""

import json
import sys
import time

from stage import FILES, HERE, PANELS, sha


def freeze(experimental, trajectory):
    panels = {"experimental": experimental, "trajectory": trajectory}
    for name, value in panels.items():
        if sha(PANELS[name] / "seal.sha256") != value:
            raise ValueError(name)
    methods = ["base", "selective", "adaptive"]
    names = (
        ["stage.py", "judge_runs.py", "PLAN.md", "freeze.py"]
        + [
            "../v1/" + k
            for k in FILES + ["readback.py", "diagnostic.py", "evaluate.py", "frontier.py"]
        ]
        + [m + "/generator.py" for m in methods[1:]]
    )
    record = dict(
        frozen=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        panels=panels,
        methods=methods,
        primary="selective",
        files={k: sha(HERE / k) for k in names},
    )
    with (HERE / "protocol.json").open("x") as f:
        json.dump(record, f, indent=2)
    print(sha(HERE / "protocol.json"))


if __name__ == "__main__":
    freeze(*sys.argv[1:])
