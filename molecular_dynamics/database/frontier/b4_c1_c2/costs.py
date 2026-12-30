"""Compare like-for-like arm costs; no multiplication of incompatible clocks."""

import argparse
import csv
import io
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
C5 = HERE.parent / "c5/v1/replication/results/2026-12-29/C5-water-002"


def read(p):
    return json.loads((HERE / p).read_text())


def rows(p):
    return list(csv.DictReader((HERE / p).read_text().splitlines()))


def water(pairs):
    subset = {(p + 24, a) for p in pairs for a in ("water0", "water1")}
    costs = [
        r
        for r in rows(C5 / "costs.csv")
        if r["phase"] == "prepare" and (int(r["block"]), r["arm"]) in subset
    ]
    assert {(int(r["block"]), r["arm"]) for r in costs} == subset
    assert len(costs) == len(subset) and all(r["status"] == "ok" for r in costs)
    return sum(float(r["wall_s"]) for r in costs)


def record(name, direct, joint, reference, steps, steps_joint, passed, prep):
    # Initial water preparation and the independent comparison batch are
    # separately reported sensitivities, not added to a cached comparison twice.
    return dict(
        study=name,
        direct_steps=steps,
        trial_steps=steps_joint,
        direct_s=direct,
        trial_s=joint,
        raw_ratio=direct / joint,
        water_s=prep,
        with_water=(direct + prep) / (joint + prep),
        reference_s=reference,
        with_water_reference=(direct + prep + reference) / (joint + prep + reference),
        allowed_s_100x=direct / 100,
        accuracy_eligible=passed,
        supports_100x=bool(passed and direct / joint >= 100),
    )


def collect():
    results = []
    full = water(range(48))
    v1 = {r["label"]: r for r in rows("v1/results/2026-12-30/Analysis/summary.csv")}
    for arm in ("joint", "small"):
        d, j = v1["direct"], v1[arm]
        assert j["qualifies_100x"] == "False"
        results.append(
            record(
                "V1-" + arm,
                float(d["total_s"]),
                float(j["total_s"]),
                float(v1["ref"]["total_s"]),
                int(d["n"]) * 100,
                int(j["n"]) * 100,
                d["quality"] == j["quality"] == "True",
                full,
            )
        )
    for version in (2, 5):
        times = read(f"v{version}/analysis/costs.json")
        decision = read(f"v{version}/analysis/decision.json")
        past = read("v2/analysis/costs.json")
        assert abs(full - past["legacy_water_preparation_s"]) < 1e-9
        # C5 already includes the water cost. Do not charge it twice.
        results.append(
            record(
                "V" + str(version),
                times["direct_s"],
                times["screen_s"],
                past["legacy_c5_including_reference_s"] - full,
                38400,
                26880,
                decision["strict"] and decision["acceptable"],
                full,
            )
        )
    d3 = read("v3/results/2026-12-30/V3/analysis/decision.json")
    t3 = d3["arm_seconds"]
    results.append(
        record(
            "V3",
            t3["direct"],
            t3["joint"],
            t3["ref"],
            60000,
            60000,
            d3["comparable"],
            water(range(0, 43, 3)),
        )
    )
    d4 = read("v4/results/2026-12-30/Analysis/decision.json")
    t4 = d4["costs_s"]
    results.append(
        record("V4", t4["direct"], t4["joint"], t4["ref"], 9600, 7200, d4["strict_quality"], full)
    )
    return sorted(results, key=lambda r: r["study"])


def main(check):
    data = collect()
    stream = io.StringIO()
    table = csv.DictWriter(stream, fieldnames=list(data[0]), lineterminator="\n")
    table.writeheader()
    table.writerows(data)
    path = HERE / "costs.csv"
    if check:
        assert path.read_text() == stream.getvalue()
        assert not any(r["accuracy_eligible"] or r["supports_100x"] for r in data)
    else:
        with path.open("x") as f:
            f.write(stream.getvalue())
    for r in data:
        print(
            r["study"],
            *(
                round(r[k], 4)
                for k in ["direct_s", "trial_s", "raw_ratio", "with_water", "with_water_reference"]
            ),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    main(parser.parse_args().check)
