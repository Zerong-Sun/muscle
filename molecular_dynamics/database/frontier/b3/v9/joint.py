"""Post-disclosure only. Verify co-occurrence within the same direct launch."""

from audit import table, write, change, metrics, Geometry, decode, BLIND, HERE, RESULT, build
from pathlib import Path
import numpy as np
import tempfile, sys


def events(panel, batch, methods):
    for method in methods:
        root = BLIND / method if batch == "blind" else RESULT / ("dev-" + method) / method
        jobs = {}
        for r in table(root / "rounds.csv"):
            jobs.setdefault(r["run"], []).append(r)
        for t in table(root / "scores/discoveries.csv"):
            if t["kind"] != "positive" or t["arm"] not in ("direct", "hybrid"):
                continue
            case = t["case"]
            a, b = [np.load(panel / side / (case + ".npy")) for side in ["public", "sealed"]]
            g = Geometry(a)
            target = change(g, b)
            _, x, nodes, pool, chosen, feats = decode(root, panel / "public", jobs[t["run"]])
            for j, node in enumerate(nodes):
                if j % 8 >= 4:
                    continue
                hit, rb, ra = metrics(a, b, x[j])
                if node["parent"] >= 0 or node["proposal"] < 0:
                    if min(rb) > 0.14:
                        continue
                    n = None
                else:
                    n = int(
                        (
                            change(g, pool[node["proposal"]]) & change(g, x[j, -3:]).all(0) & target
                        ).sum()
                    )
                closest = int(rb.argmin())
                yield dict(
                    panel=batch,
                    case=case,
                    method=method,
                    run=t["run"],
                    node=j,
                    proposal=node["proposal"],
                    target_kept=n,
                    hit_frames=hit.sum(),
                    last3=hit[-3:].sum(),
                    best_B_nm=rb[closest],
                    same_frame_A_nm=ra[closest],
                    frame=closest,
                    gate=node["gate"],
                )


if __name__ == "__main__":
    out = Path(sys.argv[1])
    with tempfile.TemporaryDirectory() as tmp:
        panel = Path(tmp) / "dev"
        build(panel)
        data = list(events(panel, "dev", ["compact", "opening", "diffuse"])) + list(
            events(HERE / "exam", "blind", ["compact", "diffuse"])
        )
    for r in table(out / "contacts.csv"):
        rows = [
            x
            for x in data
            if all(x[k] == r[k] for k in ("panel", "case", "method"))
            and x["target_kept"] is not None
        ]
        if rows:
            assert len(rows) == int(r["launches"]) and sum(
                x["target_kept"] >= 3 for x in rows
            ) == int(r["target_kept3"])
    write(out / "joint.csv", data)
