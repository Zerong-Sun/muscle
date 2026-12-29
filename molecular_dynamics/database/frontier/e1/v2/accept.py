"""Time independent X03 and X05 verification, including reference reads and computing all scores."""

import json
import resource
import subprocess
import sys
from pathlib import Path
from time import perf_counter

from batch import ROOT, environment, stamp


def run(folder, stage):
    from x05 import CFG

    order = ["cold", "topology", "async"] if stage == "X03" else CFG["arms"]
    assert stage in ("X03", "X05")
    folder.mkdir(parents=True)
    with (folder / "process.jsonl").open("x") as ledger:
        for slot, arm in enumerate(order + order[::-1]):
            with (folder / f"{slot}.json").open("xb") as out:
                used = resource.getrusage(resource.RUSAGE_CHILDREN)
                t = perf_counter()
                start = stamp()
                p = subprocess.run(
                    [sys.executable, "-B", ROOT / "replay.py", arm, stage],
                    env=environment("stock", None),
                    stdout=out,
                )
                wall = perf_counter() - t
                end = resource.getrusage(resource.RUSAGE_CHILDREN)
                cpu = end.ru_utime + end.ru_stime - used.ru_utime - used.ru_stime
                print(
                    json.dumps(
                        dict(
                            slot=slot,
                            arm=arm,
                            start=start,
                            end=stamp(),
                            wall_s=wall,
                            cpu_s=cpu,
                            rc=p.returncode,
                        )
                    ),
                    file=ledger,
                    flush=True,
                )
                p.check_returncode()


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2])
