"""Paired exploration equality, attribution, confirmation, stricter external-arrival check."""

import sys
from pathlib import Path

import numpy as np
from stage import OLD, V2

sys.path.insert(0, str(OLD))
from model import WIDTH, rms
from readback import read
from search import digest, table


def compare(panel, left, right, source):
    pairs = []
    summary = []
    reach = []

    def byrun(path):
        return {r["run"]: r for r in read(path / "scores" / "discoveries.csv")}

    base, local = byrun(left), byrun(right)
    assert base.keys() == local.keys()
    for key, b in base.items():
        q = local[key]
        for name in (
            "raw_n",
            "raw_match",
            "valid_raw_match",
            "selected_match",
            "geometric_frames",
            "geometric_tails",
            "closest_explore_nm",
            "closest_raw_nm",
        ):
            if b[name] != q[name]:
                raise ValueError(f"{key}: mismatch in {name}")
        changed = 0
        for i in range(1, 5):
            p = f"{key}_{i}.npz"
            with (
                np.load(left / "predictions" / p) as old,
                np.load(right / "predictions" / p) as new,
            ):
                if i == 1:
                    for field in ("pool", "feats", "selected"):
                        np.testing.assert_array_equal(old[field], new[field])
                np.testing.assert_array_equal(old["traces"][:4], new["traces"][:4])
                changed += sum(
                    not np.array_equal(x, y)
                    for x, y in zip(old["traces"][4:], new["traces"][4:])  # noqa: B905
                )
        pairs.append(
            dict(
                panel=panel,
                run=key,
                kind=b["kind"],
                arm=b["arm"],
                verified_exploration_segments=16,
                changed_challenges=changed,
                old_n=b["nominated"],
                new_n=q["nominated"],
                old_matched=b["nominated_match"],
                new_matched=q["nominated_match"],
                old_confirmed=b["confirmed"],
                new_confirmed=q["confirmed"],
                old_alarm=b["alert"],
                new_alarm=q["alert"],
            )
        )
    for mode, d, rows in [("base", left, base), ("local", right, local)]:
        for kind in ["positive", "control"]:
            for arm in ["restart", "direct", "frontier", "hybrid", "reap_like", "all"]:
                a = [
                    q
                    for q in rows.values()
                    if q["kind"] == kind and (arm == "all" or q["arm"] == arm)
                ]
                outcome = "confirmed" if kind == "positive" else "alert"
                successful = {q["case"] for q in a if int(q[outcome])}
                summary.append(
                    dict(
                        panel=panel,
                        gate=mode,
                        kind=kind,
                        arm=arm,
                        cases=len({q["case"] for q in a}),
                        runs=len(a),
                        steps=sum(int(q["exposure_steps"]) for q in a),
                        cpu_s=sum(float(q["cpu_s"]) for q in a),
                        **{
                            k: sum(int(q[k]) for q in a)
                            for k in (
                                "raw_match",
                                "valid_raw_match",
                                "selected_match",
                                "geometric_frames",
                                "geometric_tails",
                                "nominated",
                                "nominated_match",
                                "both_pass",
                                "rejected",
                                "independent_repeat",
                                "unassigned",
                            )
                        },
                        outcome=outcome,
                        events=sum(int(q[outcome]) for q in a),
                        affected_cases=" ".join(sorted(successful)),
                    )
                )
        nodes = {(r["run"], int(r["id"])): r for r in read(d / "segments.csv")}
        for q in read(d / "scores" / "validation.csv"):
            if not q["local_round"]:
                continue
            run = q["run"]
            k = int(q["node"])
            a = np.load(source / (q["case"] + ".npy"))
            with np.load(d / "predictions" / f"{run}_1.npz") as first:
                pool = first["pool"]
            with np.load(d / "predictions" / f"{run}_{k // 8 + 1}.npz") as data:
                center = a + data["traces"][k % 8, -1] / 10000

            def start(j, nodes=nodes, run=run, pool=pool, a=a):
                root = int(nodes[run, j]["root"])
                proposal = int(nodes[run, root]["proposal"])
                return pool[proposal] if proposal >= 0 else a

            for j in map(int, q["other_nodes"].split()):

                def dist(x, center=center):
                    return float(rms(x, center))

                reach.append(
                    dict(
                        panel=panel,
                        gate=mode,
                        run=run,
                        node=k,
                        other=j,
                        status=q["status"],
                        root1_nm=dist(start(k)),
                        root2_nm=dist(start(j)),
                        both_start_outside=int(min(dist(start(k)), dist(start(j))) > WIDTH),
                        other_start_outside=int(dist(start(j)) > WIDTH),
                    )
                )
    return pairs, summary, reach


def main(folder, out):
    groups = []
    for line in (folder / "pair.sha256").read_text().splitlines():
        expected, f = line.split()
        if digest(folder / f) != expected:
            raise ValueError("wrong pair")
    groups.append(
        compare("dev", OLD / "results/2026-12-29/r01", folder / "dev-local", OLD / "panel/public")
    )
    groups.append(
        compare("hold", folder / "hold-base", folder / "hold-local", V2 / "heldout/public")
    )
    out.mkdir(parents=True)
    for i, name in enumerate(("pairs", "methods", "independence")):
        rows = groups[0][i] + groups[1][i]
        table(out / f"{name}.csv", rows)
        print(name, len(rows))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
