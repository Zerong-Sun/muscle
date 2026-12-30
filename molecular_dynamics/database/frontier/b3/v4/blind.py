"""Seal the planned methods and all A-only predictions before importing any held-out judge."""

import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from judge_runs import collect, judge
from stage import FILES, HERE, PANELS, run, sha


def now():
    return time.strftime("%Y-%m-%dT%H:%M:%S%z")


def lock(primary, other, **panels):
    assert set(panels) <= {"crystal", "replicas"} and panels
    for name, value in panels.items():
        assert sha(PANELS[name] / "seal.sha256") == value
    methods = ["selective", primary, *other]
    assert len(set(methods)) == len(methods)
    paths = ["stage.py", "judge_runs.py", "blind.py", "PLAN.md", "../v3/selective/generator.py"]
    paths.append("additional_run.py")
    paths += [
        "../v1/" + name
        for name in FILES + ["readback.py", "evaluate.py", "diagnostic.py", "frontier.py"]
    ]
    paths += [f"{m}/generator.py" for m in methods[1:]]
    record = dict(
        frozen=now(),
        panels=panels,
        methods=methods,
        primary=primary,
        files={k: sha(HERE / k) for k in paths},
    )
    with (HERE / "protocol.json").open("x") as f:
        json.dump(record, f, indent=2)
    print("protocol", sha(HERE / "protocol.json"), flush=True)


def check():
    protocol = json.loads((HERE / "protocol.json").read_text())
    for name, expected in protocol["files"].items():
        if sha(HERE / name) != expected:
            raise ValueError(name)
    for p, s in protocol["panels"].items():
        if sha(PANELS[p] / "seal.sha256") != s:
            raise ValueError(p)
    return protocol


def execute(folder):
    protocol = check()
    panels = protocol["panels"]
    methods = protocol["methods"]
    folder.mkdir(parents=True)
    with ThreadPoolExecutor(4) as ex:
        jobs = [ex.submit(run, p, m, folder / f"{p}-{m}") for p in panels for m in methods]
        for job in jobs:
            job.result()
    inputs = collect(folder, panels, methods)
    assert check() == protocol
    with (folder / "receipts.json").open("x") as f:
        json.dump(
            dict(search=inputs, protocol=sha(HERE / "protocol.json"), panels=panels, frozen=now()),
            f,
            indent=2,
        )
    print("receipts", sha(folder / "receipts.json"), flush=True)
    for name, receipt in inputs.items():
        p, m = name.split("-")
        judge(p, m, folder / name, receipt, panels[p])


if __name__ == "__main__":
    execute(Path(sys.argv[1]))
