"""Check all C5 evidence and reconcile the 26 B1 cases with the official release."""

import argparse
import math
import tempfile
from pathlib import Path

from .physical.common import digest, dump, output_digest, read, table
from .physical.score import RAW, RESULT, rows

V1 = Path(__file__).resolve().parent
FRONTIER = V1.parents[1]
DATE = RESULT.parent.name
B1 = FRONTIER / "b1/v1/results" / DATE / "05-handoff"
RELEASE = RESULT.parent / "C5-release-001"


def evidence(name):
    return V1 / name / "results" / DATE / f"C5-{name}-001"


def check_handoff():
    current = read(B1 / "release.json")
    c5 = read(evidence("handoff") / "meta.json")
    if (
        current["states_sha256"] != c5["b1"]["states"]
        or current["records_sha256"] != c5["sources"]["records_sha256"]
        or current["split"] != {"regression": c5["joined_ids"]}
    ):
        raise ValueError("upstream release changed, redo handoff review")
    for file, expected in current["source_hashes"].items():
        if digest(V1.parents[4] / file) != expected:
            raise ValueError(f"unrecognized source {file}")
    bycase = {r["case"]: r for r in rows(evidence("handoff") / "cases.csv")}
    official = rows(B1 / "crosswalk.csv")
    if (
        len(bycase) != len(official)
        or len({r["case"] for r in official}) != current["matched_cases"]
    ):
        raise ValueError("condition count changed")
    fields = {
        "decision": "b1_decision",
        "joined_ids": "a2_records",
        "a2_within_segment": "a2_valid_time",
        "b1_time": "b1_valid_time",
        "exploratory_passes": "resplit_passes",
    }
    for row in official:
        c = bycase[row["case"]]
        if (
            any(c[k] != row[v] for k, v in fields.items())
            or c["b1_time"] != "False"
            or c["exit_eligible_records"] != "0"
        ):
            raise ValueError("condition changed or needs an independent state review")
    return {
        "conditions": len(official),
        "regression_records": current["split"]["regression"],
        "state_clock_labels": 0,
        "held_out_experiment": False,
    }


def fixed_limit(group, repeats_failed):
    if repeats_failed or int(group["disagreements"]):
        return None
    return min(
        100.0,
        -100 * math.log(0.0125) / (int(group["draws_per_block"]) * math.sqrt(int(group["blocks"]))),
    )


def check_locks():
    for name, base in [("scoring.lock", V1 / "physical"), ("power.lock", V1)]:
        lines = (V1 / "physical" / name).read_text().splitlines()
        for line in lines[1:]:
            sha, file = line.split()
            if digest(base / file) != sha:
                raise ValueError(f"changed after lock: {file}")


def build(dest):
    check_locks()
    handoff = check_handoff()
    packet = {}
    ledger = []
    for name, folder, index, key in [
        ("archive", evidence("archive"), "meta.json", "results_sha256"),
        ("handoff", evidence("handoff"), "meta.json", "outputs"),
        ("controls", evidence("controls"), "manifest.json", "files"),
        ("temperature", evidence("temperature"), "meta.json", "outputs"),
        ("physical", RAW, "sealed.json", "sha256"),
        ("score", RESULT, "manifest.json", "sha256"),
    ]:
        meta = read(folder / index)
        if output_digest(folder, meta[key]) != meta[key]:
            raise ValueError(f"data changed for {name}")
        rel = str((folder / index).relative_to(V1))
        packet[rel] = digest(folder / index)
        ledger.append(
            dict(
                phase=name,
                run=folder.name,
                wall_s=meta["wall_s"],
                cpu_s=meta["cpu_s"],
                gpu_count=meta.get("gpu_count", 0),
                gpu_active_s=meta.get("gpu_s", "" if name == "physical" else 0),
                fee="unknown",
                source=rel,
            )
        )
    controls = rows(evidence("controls") / "validation.csv")
    if len(controls) != 6 or not all(r["passed"] == "True" for r in controls):
        raise ValueError("synthetic checks failed")
    q = read(RESULT / "quality.json")
    if (
        q["train"]
        or q["valid_state_clock"]
        or q["physical_time_labels"]
        or q["external_validation"]
    ):
        raise ValueError("invalid time or training grant")
    table(dest / "costs.csv", ledger)
    dump(
        dest / "decision.json",
        dict(
            upstream=handoff,
            synthetic_pass=len(controls),
            historical_pairs=len(rows(evidence("archive") / "runs.csv")),
            production_trajectories=q["trajectories"] - q["arm_counts"]["dev"],
            paired_rows=q["pairs"],
            local_response={
                r["group"]: dict(
                    difference=r["difference"],
                    magnitude=r["magnitude"],
                    fixed_panel_upper_pp=fixed_limit(r, q["repeat_mismatch"]),
                    population_upper_pp=float(r["conservative_upper_pp"]),
                )
                for r in rows(RESULT / "environment.csv")
            },
            protocol_margins={
                r["group"]: r["magnitude"] for r in rows(RESULT / "protocol_bias.csv")
            },
            use="proposal_and_diagnostics_only",
            train=False,
            rate=False,
            exit=False,
            weight=False,
            source_hashes=packet,
            official_b1=output_digest(B1, ["crosswalk.csv", "release.json"]),
            code=digest(Path(__file__)),
        ),
    )
    return output_digest(dest, ["costs.csv", "decision.json"])


def main(write):
    if write and RELEASE.exists():
        raise FileExistsError(RELEASE)
    with tempfile.TemporaryDirectory(dir=RESULT.parent if write else None) as d:
        dest = Path(d) / "release"
        dest.mkdir()
        check = build(dest)
        if write:
            dest.rename(RELEASE)
        elif output_digest(RELEASE, check) != check:
            raise ValueError("release mismatch")
    print("C5 release verified", check)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    main(parser.parse_args().write)
