"""Secondary recurrence audit. Never feeds back into selection or primary scoring."""

import json
import sys
from collections import defaultdict
from pathlib import Path

from model import WIDTH, rms
from policy import SEEDS
from readback import decode, nominations, verify
from search import HERE, table


def export(run, panel, out):
    receipt = json.loads((run / "scores/audit.json").read_text())["receipt"]
    stages = verify(run, panel / "public", receipt)
    groups = defaultdict(list)
    for job, rounds in stages.items():
        a, xyz, nodes, *_ = decode(run, panel / "public", rounds)
        seed = int(rounds[0]["seed"])
        for k, pair, other in nominations(nodes, xyz):
            if any(nodes[p]["gate"] != "pass" for p in pair):
                continue
            origin = nodes[nodes[k]["root"]]
            record = dict(
                run=job,
                node=k,
                root=origin["id"],
                origin=origin["source"],
                raw_index=origin["proposal"],
                seed=seed,
                branch=nodes[k]["source"],
                rmsd_from_A_nm=nodes[k]["radius"],
                changes=nodes[k]["contacts"],
                within_run_repeat=bool(other),
                xyz_file="predictions/" + rounds[k // 8]["path"],
                trace_row=k % 8,
                valid_structure=True,
                valid_population=False,
                valid_time=False,
                valid_force=False,
                usage="review_only",
            )
            group = (rounds[0]["case"], rounds[0]["arm"])
            groups[group].append((record, xyz[k, -3:]))
    rows = []
    for (case, arm), items in groups.items():
        for rec, tail in items:
            # First three seeds as probes. Last three supply independent witnesses.
            probe = rec["seed"] in SEEDS[:3]
            matches = []
            if probe:
                for compare, other in items:
                    if compare["seed"] in SEEDS[:3]:
                        continue
                    if max(rms(other, tail[-1]).max(), rms(tail, other[-1]).max()) <= WIDTH:
                        matches.append(compare)
            rows.append(
                dict(
                    case=case,
                    arm=arm,
                    **rec,
                    role="probe" if probe else "witness",
                    witness_seeds=len({m["seed"] for m in matches}) if probe else None,
                    partners=" ".join(f"{m['run']}@{m['node']}" for m in matches),
                )
            )
    table(out, rows)


if __name__ == "__main__":
    export(Path(sys.argv[1]), HERE / sys.argv[2], Path(sys.argv[3]))
