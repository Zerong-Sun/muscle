"""Audit all hidden matches upstream of the unchanged 6+2 selection."""

from audit import B, HERE, RESULT, BLIND, Geometry, change, table, write, decode, metrics, build
import numpy as np
import sys, tempfile
from pathlib import Path


def raw(folder, path, panel):
    rounds = table(path / "rounds.csv")
    for t in table(path / "scores/discoveries.csv"):
        if t["arm"] != "direct" or t["kind"] != "positive" or int(t["raw_match"]) == 0:
            continue
        case = t["case"]
        a, b = [np.load(folder / side / (case + ".npy")) for side in ("public", "sealed")]
        _, _, _, pool, picks, feat = decode(
            path, folder / "public", [r for r in rounds if r["run"] == t["run"]]
        )
        g = Geometry(a)
        target = change(g, b)
        hits, rb, ra = metrics(a, b, pool.astype(float))
        assert hits.sum() == int(t["raw_match"])
        for i in np.flatnonzero(hits):
            good, retained, n, dist = g.features(pool[i].astype(float))
            overlap = change(g, pool[i]) & target
            yield dict(
                panel=panel,
                method=path.name,
                case=case,
                seed=t["seed"],
                index=i,
                legal=bool(good),
                retained=retained,
                dist_A=dist,
                dist_B=rb[i],
                changed=n,
                target=overlap.sum(),
                target_open=(overlap & g.native).sum(),
                target_close=(overlap & ~g.native).sum(),
                selected=int(i in picks),
                choices=" ".join(map(str, picks)),
                best_selected_nm=min(rb[picks[picks >= 0]]),
            )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "dev"
        build(p)
        rows = [
            x
            for path in sorted(RESULT.glob("dev-*/*"))
            if path.is_dir()
            for x in raw(p, path, "dev")
        ]
        if sys.argv[2:] == ["dev"]:
            write(Path(sys.argv[1]), rows)
            sys.exit(0)
        q = Path(tmp) / "transfer"
        build(q, True)
        import json

        for m in json.loads((HERE / "protocol.json").read_text())["methods"]:
            rows += list(raw(q, RESULT / ("transfer-" + m) / m, "transfer"))
            rows += list(raw(HERE / "exam", BLIND / m, "blind"))
        write(Path(sys.argv[1]), rows)
