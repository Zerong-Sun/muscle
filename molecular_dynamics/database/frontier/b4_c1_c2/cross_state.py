"""Collect decision counts and actual cost boundaries. Missing direct cost is never zero."""

import argparse
import csv
import io
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(p):
    return json.loads((HERE / p).read_text())


def collect():
    rows = []

    def record(label, system, target, passed, n, scope, t, direct=None):
        assert 0 <= passed <= n and t > 0
        rows.append(
            dict(
                study=label,
                system=system,
                target=target,
                passed=passed,
                denominator=n,
                measured_scope=scope,
                wall_s=t,
                direct_s=direct,
                quality_matched_ratio=None,
                supports_100x=False,
            )
        )

    adk = load("v6/results/2026-12-30/Analysis/decision.json")
    assert adk["direct"]["first"] == 0
    direct = adk["direct"]["cost_s"]
    record(
        "V6",
        "AdK",
        "ordered_geometry",
        adk["jump"]["eligible"],
        3,
        "generation",
        adk["jump"]["cost_s"],
        direct,
    )
    for ver in (7, 9, 12):
        path = f"v{ver}/results/2026-12-30/V{ver}/analysis/"
        d = load(path + "decision.json")
        if ver == 7:
            with (HERE / path / "summary.csv").open() as f:
                observations = list(csv.DictReader(f))
            assert len(observations) == 8 and sum(int(v["direct_hits"]) for v in observations) == 0
            count = sum(
                v["accepted_monotone"] == "True" and int(v["flips_final_nodes"]) == 0
                for v in observations
            )
            t = d["times"]["end_to_end_s"]
        else:
            count = d["summary"]["accepted"]
            assert d["summary"]["direct_hits"] == 0
            t = d["times"]["all_s"]
        record(
            "V" + str(ver),
            "1kwgA03",
            "ordered_geometry",
            count,
            8,
            "joint_including_start_checks",
            t,
        )
    for key in ("open", "conditional"):
        path = f"v10/results/2026-12-30/{key}-analysis/"
        d = load(path + "decision.json")
        record(
            "V10-" + key,
            "AdK",
            "ordered_geometry",
            d["eligible"],
            3,
            "generation",
            load(path + "total.json")["all_s"],
            direct,
        )
    for ver in (8, 11):
        path = f"v{ver}/analysis/"
        s = load(path + "summary.json")
        c = load(path + "costs.json")
        assert s["direct"]["slots_final3"] == 0
        record(
            "V" + str(ver),
            "1gcyA02",
            "local_end",
            s["generate"]["slots_final3"],
            16,
            "generation",
            c["generate"]["total_s"],
            c["direct"]["total_s"],
        )
        if ver == 11:
            record(
                "V11-excluded",
                "1gcyA02",
                "unforced_contact_check",
                s["generate"]["excluded"]["qualified"],
                16,
                "same_as_V11",
                c["generate"]["total_s"],
                c["direct"]["total_s"],
            )
    hold = load("v13/results/2026-12-30/analysis/decision.json")["arms"]
    assert hold["direct"]["first_confirm_fs"] == 0
    for key in ("open", "conditional"):
        record(
            "V13-" + key,
            "AdK",
            "final_1ps",
            hold[key]["end10"],
            3,
            "cumulative_with_previous",
            hold[key]["total_s"],
            hold["direct"]["total_s"],
        )
    return sorted(rows, key=lambda r: int(r["study"].split("-")[0][1:]))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    rows = collect()
    s = io.StringIO()
    table = csv.DictWriter(s, fieldnames=list(rows[0]), lineterminator="\n")
    table.writeheader()
    table.writerows(rows)
    out = HERE / "cross_state.csv"
    if p.parse_args().check:
        assert s.getvalue() == out.read_text()
    else:
        with out.open("x") as f:
            f.write(s.getvalue())
    print(s.getvalue())
