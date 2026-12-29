"""Read-only recheck of the additional panel and of contact overlap on archived pairs."""

import csv
import itertools
import sys
from collections import defaultdict
from pathlib import Path

import audit
import numpy as np
from model import align, distances, rms

D = audit.HERE / "results/2026-12-30"
PANELS = {
    "additional": "extension",
    "domains": "development",
    "crystal": "blind",
    "heldout": "development",
}
CASES = {"additional": "a05", "domains": "h02", "crystal": "c02", "heldout": "t10"}


def additional():
    root = audit.RUNS / "extension"
    proof = root / "receipts.json"
    assert audit.sha(proof) == "50b9c630a6b3489a8694e53273c5a061b66e610385f8d5bb80889235317d4142"
    receipt = audit.load(proof)
    assert receipt["protocol"] == audit.sha(audit.HOME / "protocol.json")
    protocol = audit.load(audit.HOME / "protocol.json")
    assert all(audit.sha(audit.HOME / name) == h for name, h in protocol["files"].items())
    assert all(receipt[k] == v for k, v in audit.load(root / "start.json").items())
    assert receipt["panels"] == {"additional": audit.sha(audit.HOME / "additional/seal.sha256")}
    assert set(receipt["search"]) == {"additional-" + m for m in protocol["methods"]}
    reports, controls, pairs = [], {}, []
    for name, h in receipt["search"].items():
        assert audit.sha(root / name / "freeze.json") == h
        reports.append(audit.inspect(root / name, controls, pairs))
    assert sum(r["runs"] for r in reports) == 540
    alerts = audit.read(audit.RUNS / "alerts.csv")
    expected = {(r["method"], r["run"], int(r["nomination"]), int(r["witness"])) for r in alerts}
    observed = {
        (p["batch"].split("-")[1], p["run"], p["node"], p["other"])
        for p in pairs
        if p["kind"] == "control"
    }
    assert expected == observed and len(expected) == len(alerts)
    return reports, pairs


def direction(u, v, a):
    du, dv = (align(np.array([u, v]), a) - a)[:, 3:-3].reshape(2, -1)
    return (du @ dv) / (np.linalg.norm(du) * np.linalg.norm(dv))


def analyze(panel, pairs):
    case = CASES[panel]
    base = audit.stage.PANELS[panel]
    folder = audit.RUNS / PANELS[panel] / (panel + "-shear")
    rounds = defaultdict(list)
    for r in audit.read(folder / "rounds.csv"):
        if r["case"] == case and r["arm"] in ("direct", "hybrid"):
            rounds[r["run"]].append(r)
    assert len(rounds) == 12
    matches = defaultdict(list)
    for q in pairs:
        if q["run"] in rounds and q["batch"] == folder.name:
            matches[q["run"]].append(q)
    trials, starts, shared = [], {}, []
    for run, rows in rounds.items():
        seed = rows[0]["seed"]
        a, x, nodes, pool, chosen, _ = audit.decode(folder, base / "public", rows)
        core = np.array(np.triu_indices(len(a) - 6, 4)) + 3
        d0 = distances(a, core)

        def changes(coords, core=core, d0=d0):
            d = distances(coords, core)
            return ((d0 <= 0.77) & (d >= 0.83)) | ((d0 >= 0.83) & (d <= 0.77))

        initial = {int(i): pool[i].astype(float) for i in chosen}
        assert len(initial) == 8 and min(initial) >= 0
        for i, j in itertools.combinations(sorted(initial), 2):
            key = (seed, i, j)
            if key in starts:
                continue
            u, v = initial[i], initial[j]
            cu, cv = changes(np.array([u, v]))
            union = int((cu | cv).sum())
            shared_count = int((cu & cv).sum())
            starts[key] = dict(
                case=case,
                seed=seed,
                index1=i,
                index2=j,
                start_nm=rms(u, v),
                cosine=direction(u, v, a),
                common=shared_count,
                union=union,
                jaccard=shared_count / union if union else "",
                pairs=0,
                confirmed_pairs=0,
            )
        for q in matches[run]:
            i, j = sorted(int(q[k]) for k in ("index1", "index2"))
            start = starts[(seed, i, j)]
            assert np.isclose(float(q["start_rms_nm"]), start["start_nm"])
            start["pairs"] += 1
            start["confirmed_pairs"] += int(q["all_match"])
            ids = [int(q[k]) for k in ("node", "launch1", "launch2", "other")]
            assert nodes[ids[0]]["root"] != nodes[ids[3]]["root"]
            c = changes(x[ids, -3:])
            assert c.sum(-1).min() >= 3
            common = c.all(axis=(0, 1))
            roots = changes(np.array([initial[i], initial[j]])).all(0)
            if case == "h02" and int(q["all_match"]):
                ref = changes(np.load(base / "sealed/h02.npy"))
                assert ref.sum() == 13
                for idx in np.flatnonzero(common):
                    shared.append(
                        dict(
                            run=run,
                            node=ids[0],
                            other=ids[3],
                            site1=int(core[0, idx]) + 1,
                            site2=int(core[1, idx]) + 1,
                            change="lost" if d0[idx] <= 0.77 else "gained",
                            both_starts=int(roots[idx]),
                            same_as_B=int(ref[idx]),
                        )
                    )
            trials.append(
                dict(
                    case=case,
                    run=run,
                    node=ids[0],
                    other=ids[3],
                    seed=seed,
                    index1=i,
                    index2=j,
                    all_match=q["all_match"],
                    min_each_frame=c.sum(-1).min(),
                    nominee=c[0].all(0).sum(),
                    check1=c[1].all(0).sum(),
                    check2=c[2].all(0).sum(),
                    witness=c[3].all(0).sum(),
                    shared_12=common.sum(),
                    shared_12_and_starts=(roots & common).sum(),
                )
            )
    assert len(starts) == 6 * 28
    return list(starts.values()), trials, shared


def main(dest, include_shared):
    if not __debug__ or dest.exists():
        raise ValueError("Run with assertions enabled and use a fresh output directory")
    reports, pairs = additional()
    groups = {
        "additional": pairs,
        "domains": audit.read(D / "development/r02/pairs.csv"),
        "crystal": audit.read(D / "released/r01/pairs.csv"),
    }
    groups["heldout"] = groups["domains"]
    starts, trials, shared = [], [], []
    for panel in PANELS:
        u, v, h = analyze(panel, groups[panel])
        shared.extend(h)
        starts.extend(u)
        trials.extend(v)
    dest.mkdir(parents=True)
    for name, rows in (
        ("summary", reports),
        ("pairs", pairs),
        ("starts", starts),
        ("contacts", trials),
        ("h02", shared),
    ):
        if name == "h02" and not include_shared:
            continue
        with (dest / (name + ".csv")).open("x", newline="") as f:
            writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(name, len(rows))


if __name__ == "__main__":
    if sys.argv[2:] not in ([], ["--shared"]):
        raise ValueError("Expected NEW_FOLDER [--shared]")
    main(Path(sys.argv[1]), bool(sys.argv[2:]))
