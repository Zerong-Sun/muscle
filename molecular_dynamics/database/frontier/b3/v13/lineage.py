"""Inspect full segment histories only after predictions and scoring."""

from audit import *
from model import norm


def traces(folder, root, run, stage):
    case = run.split("_")[0]
    job = [r for r in table(root / "rounds.csv") if r["run"] == run]
    a, b = [np.load(folder / side / (case + ".npy")) for side in ("public", "sealed")]
    g = Geometry(a)
    _, x, nodes, pool, chosen, feats = decode(root, folder / "public", job)
    delta = squared_errors(a[None], b)[0]
    active = delta >= 0.15**2
    target = change(g, b)
    for j, node in enumerate(nodes):
        hit, rb, ra = metrics(a, b, x[j])
        index = nodes[node["root"]]["proposal"]
        first = change(g, pool[index]) if index >= 0 else np.zeros_like(target)
        changed = change(g, x[j])
        kept = first & target & changed[-3:].all(0)
        local = np.sqrt(squared_errors(x[j], b)[:, active].mean(1) / delta[active].mean())
        for f in range(len(rb)):
            yield dict(
                panel=stage,
                run=run,
                node=j,
                root=node["root"],
                parent=node["parent"],
                slot=j % 8,
                proposal=index,
                gate=node["gate"],
                frame=f + 1,
                dist_A=ra[f],
                dist_B=rb[f],
                local_ratio=local[f],
                match=int(hit[f]),
                changed=changed[f].sum(),
                target_now=(changed[f] & target).sum(),
                target_at_start=(first & target).sum(),
                target_start_and_tail=kept.sum(),
                target_pairs=" ".join(f"{u + 1}-{v + 1}" for u, v in g.core[:, kept].T),
            )


def followup(out):
    # Keep every matching run of the selected method. Include both branches separately.
    cfg = json.loads((HERE / "protocol.json").read_text())
    primary = cfg["primary"]
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp) / "dev"
        t = Path(tmp) / "transfer"
        build(d)
        build(t, True)
        rows = table(out / "loss.csv")
        for label, panel in [("dev", d), ("transfer", t), ("blind", HERE / "exam")]:
            root = (BLIND if label == "blind" else RESULT / (label + "-" + primary)) / primary
            for run in sorted(
                {r["run"] for r in rows if r["method"] == primary and r["panel"] == label}
                | ({"z07_31901_direct", "z07_31901_hybrid"} if label == "dev" else set())
            ):
                yield from traces(panel, root, run, label)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    write(out / "lineage.csv", list(followup(out)))
