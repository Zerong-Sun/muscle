"""Post-disclosure only. Verify co-occurrence within the same direct launch."""

from audit import DEV, table, write, change, metrics, Geometry, decode, BLIND, HERE, RESULT, build
from pathlib import Path
import numpy as np
import tempfile, sys


def events(panel, batch, methods):
    for method in methods:
        root = BLIND / method if batch == "blind" else RESULT / (batch + "-" + method) / method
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
        data = list(events(panel, "dev", DEV))
        if sys.argv[2:] != ["dev"]:
            import json

            methods = json.loads((HERE / "protocol.json").read_text())["methods"]
            q = panel.parent / "transfer"
            build(q, True)
            data += list(events(q, "transfer", methods)) + list(
                events(HERE / "exam", "blind", methods)
            )
    summary = []
    for r in table(out / "contacts.csv"):
        if r["kind"] != "positive":
            continue
        group = [x for x in data if all(x[k] == r[k] for k in ("panel", "case", "method"))]
        starts = [x for x in group if x["target_kept"] is not None]
        good = [x for x in starts if x["target_kept"] >= 3]
        assert len(starts) == int(r["launches"]) and len(good) == int(r["target_kept3"])
        hits = [x for x in good if x["hit_frames"]]
        summary.append(
            dict(
                panel=r["panel"],
                case=r["case"],
                method=r["method"],
                launches=len(starts),
                target_kept3=len(good),
                frames_in_launches=sum(x["hit_frames"] for x in starts),
                joint=len(hits),
                joint_tail=sum(x["last3"] == 3 for x in hits),
                joint_pass=sum(x["last3"] == 3 and x["gate"] == "pass" for x in hits),
                closest_if_kept=min((x["best_B_nm"] for x in good), default=""),
                max_kept_if_hit=max(
                    (x["target_kept"] for x in starts if x["hit_frames"]), default=""
                ),
            )
        )
    write(out / "joint.csv", data)
    write(out / "same_segment.csv", summary)
