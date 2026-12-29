"""Review the union of the two sequence flags without rerunning structural alignment."""

import argparse
import json
from itertools import product
from pathlib import Path

from . import run


def sequence_flags(cases, pool):
    cache = {}
    aligner = run.local_aligner()
    gapless, local = set(), set()
    for i, pair in enumerate(cases):
        for a, b in product(pair, pool):
            flags = run.signals(a, b, aligner, cache)
            if flags["ungapped"]:
                gapless.add(i)
            if flags["gapped"]:
                local.add(i)
    return dict(
        ungapped=len(gapless),
        gapped=len(local),
        either=len(gapless | local),
        both=len(gapless & local),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--key", type=Path, required=True)
    parser.add_argument("--b3", type=Path, default=run.B3)
    args = parser.parse_args()
    report = json.loads(run.REPORT.read_bytes())
    run.validate(report)
    cases, _ = run.blind(args.key)
    counts = sequence_flags(cases, run.reference_domains() + run.earlier_panels(args.b3))
    direct = report["screening"][1]["direct"]
    if any(counts[k] != direct[k] for k in ("gapped", "ungapped")):
        raise ValueError("sequence and structure reports disagree")
    print(json.dumps(counts, sort_keys=True))


if __name__ == "__main__":
    main()
