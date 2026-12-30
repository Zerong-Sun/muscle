"""Post-lock additional cohort. Reuse every method without changing predictions or criteria."""

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from blind import check, now
from judge_runs import collect, judge
from stage import HERE, PANELS, run, sha


def execute(folder, seal, protocol_sha):
    assert sha(HERE / "protocol.json") == protocol_sha
    protocol = check()
    p = "additional"
    assert sha(PANELS[p] / "seal.sha256") == seal
    methods = protocol["methods"]
    folder.mkdir(parents=True)
    metadata = dict(started=now(), protocol=protocol_sha, panels={p: seal})
    (folder / "start.json").write_text(json.dumps(metadata, indent=2))
    with ThreadPoolExecutor(3) as ex:
        jobs = [ex.submit(run, p, m, folder / f"{p}-{m}") for m in methods]
        for job in jobs:
            job.result()
    assert check() == protocol
    inputs = collect(folder, [p], methods)
    with (folder / "receipts.json").open("x") as f:
        json.dump(dict(**metadata, search=inputs, frozen=now()), f, indent=2)
    for m in methods:
        name = f"{p}-{m}"
        judge(p, m, folder / name, inputs[name], seal)


if __name__ == "__main__":
    execute(Path(sys.argv[1]), *sys.argv[2:])
