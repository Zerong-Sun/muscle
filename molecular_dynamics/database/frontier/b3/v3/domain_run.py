"""Independent extension on larger domains using the already frozen generator set."""

import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from judge_runs import collect, judge
from stage import HERE, PANELS, run, sha

PROTOCOL = "9addc2b2799ff6db5a1101d342e77435ea1371af7ce475b41b783c4d3e015979"


def extend(folder, seal):
    assert sha(HERE / "protocol.json") == PROTOCOL
    config = json.loads((HERE / "protocol.json").read_text())
    for name, v in config["files"].items():
        assert sha(HERE / name) == v, name
    p = "domains"
    PANELS[p] = HERE / p
    if sha(PANELS[p] / "seal.sha256") != seal:
        raise ValueError("wrong extension seal")
    folder.mkdir(parents=True)
    methods = config["methods"]
    extra = dict(
        protocol=PROTOCOL,
        plan=sha(HERE / "DOMAIN_PLAN.md"),
        runner=sha(HERE / "domain_run.py"),
        panels={p: seal},
        started=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    )
    (folder / "start.json").write_text(json.dumps(extra, indent=2) + "\n")
    with ThreadPoolExecutor(3) as ex:
        jobs = [ex.submit(run, p, m, folder / f"{p}-{m}") for m in methods]
        for job in jobs:
            job.result()
    inputs = collect(folder, [p], methods)
    record = dict(**extra, search=inputs, frozen=time.strftime("%Y-%m-%dT%H:%M:%S%z"))
    (folder / "receipts.json").write_text(json.dumps(record, indent=2) + "\n")
    for m in methods:
        name = f"{p}-{m}"
        judge(p, m, folder / name, inputs[name], seal)


if __name__ == "__main__":
    extend(Path(sys.argv[1]), sys.argv[2])
