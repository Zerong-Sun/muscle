"""Match v1, v2 and explicit-water evidence without substituting another window or ID."""

import csv
from pathlib import Path

from setup_b2 import HERE, INPUT, RESULT, read, table

WATER = HERE / "water/results/2026-12-29_B2_water_001"


def read_rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def intersection(first, second, water):
    a, b, c = (set(s.split()) for s in (first, second, water))
    assert c <= a
    shared = sorted(a & b & c, key=lambda s: tuple(map(int, s.split("-"))))
    sites = {i for pair in shared for i in pair.split("-")}
    return " ".join(shared), len(shared) >= 2 and len(sites) >= 4


def crosscheck(dest=RESULT):
    design = read(HERE / "concordance.json")
    old = read_rows(INPUT / "review.csv")
    water = read_rows(WATER / "scores.csv")
    new = read_rows(RESULT / "costs.csv")
    panel = []
    for v in old:
        wet = [
            r
            for r in water
            if r["source"] == v["record_id"] and int(r["step"]) == design["restart_steps"]
        ]
        assert len(wet) == 1 and not wet[0]["error"]
        w = wet[0]
        current = [
            r
            for r in new
            if r["arm"] == "fixed"
            and int(r["steps"]) == design["prefix"]
            and all(r[k] == v[k] for k in design["match"])
        ]
        assert current and len({r["case"] for r in current}) == 1
        m = current[0]
        pairs, ok = intersection(v["pair_ids"], m["pair_ids"], w["retained_pair_ids"])
        keep = ok and all(int(r["same_group"]) for r in (v, m, w)) and not int(w["a_tail_group"])
        large = keep and all(int(r["large"]) for r in (v, m, w))
        panel.append(
            dict(
                record_id=v["record_id"],
                domain=v["domain"],
                method=v["method"],
                placed_sha256=v["placed_sha256"],
                v1_case=v["index"],
                v2_case=m["case"],
                water_case=w["key"],
                v1_pairs=v["pair_ids"],
                v2_pairs=m["pair_ids"],
                water_pairs=w["retained_pair_ids"],
                v2_pass=m["same_group"],
                water_pass=w["same_group"],
                matched_control=w["a_tail_group"],
                shared_pairs=pairs,
                pass_all=int(keep),
                large_all=int(large),
                source_placed=f"{m['domain']}_{m['seed']}_paired/md_{int(m['id']):02d}.npz",
                valid_structure=True,
                valid_time=False,
                valid_population=False,
                valid_force=False,
                state="unknown",
            )
        )
    assert len(panel) == len({r["placed_sha256"] for r in panel}) == 17
    table(Path(dest) / "concordance.csv", panel)
    supported = []
    for r in panel:
        if not r["pass_all"]:
            continue
        paths = dict(
            topology=f"../../../../internal/data/{r['domain']}.pdb",
            start=r["source_placed"],
            array_key="placed",
            coordinate_unit="nm",
        )
        for j in (1, 2):
            paths[f"original_{j}"] = (
                f"../../../v1/results/{INPUT.name}/challenge/case_{int(r['v1_case']):03d}_{j}.npz"
            )
            paths[f"repeat_{j}"] = f"challenge/case_{int(r['v2_case']):03d}_{j}.npz"
            paths[f"water_{j}"] = f"../../water/results/{WATER.name}/{r['water_case']}_{j}.npz"
        for key, path in paths.items():
            if key not in ("array_key", "coordinate_unit"):
                assert (RESULT / path).is_file(), path
        supported.append(dict(**r, **paths))
    table(Path(dest) / "supported.csv", supported)
    print(
        {
            k: sum(int(r[k]) for r in panel)
            for k in ("v2_pass", "water_pass", "matched_control", "pass_all", "large_all")
        }
    )


if __name__ == "__main__":
    crosscheck()
