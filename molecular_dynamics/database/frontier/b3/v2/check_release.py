"""Offline release checks. Requires only the standard library."""

import csv
import hashlib
import json
import re
from pathlib import Path
from urllib.parse import unquote

V = Path(__file__).resolve().parent
B = V.parent
REPO = V.parents[4]
D = V / "results/2026-12-29"
A = V / "atomic/results/2026-12-29"


def rows(p):
    with p.open(newline="") as f:
        return list(csv.DictReader(f))


def check_links():
    count = 0
    pages = list(B.rglob("*.md")) + [
        REPO / p
        for p in (
            "README.md",
            "prd/dynamic_protein_generation.md",
            "molecular_dynamics/README.md",
            "molecular_dynamics/database/README.md",
            "molecular_dynamics/database/frontier/README.md",
        )
    ]
    for md in pages:
        for url in re.findall(r"\]\(([^)]+)\)", md.read_text()):
            if "://" in url:
                continue
            if B not in md.parents and "b3/" not in url and url != "#b3":
                continue
            file, _, mark = unquote(url).partition("#")
            path = md.parent / file if file else md
            assert path.exists(), (md, url)
            if mark:
                assert f'id="{mark}"' in path.read_text(), (md, url)
            count += 1
    data = rows(REPO / "prd/dynamic_protein_tracks.csv")
    b3 = [r for r in data if next(iter(r.values())) == "B3"]
    assert len(b3) == 1 and "v2" in list(b3[0].values())[-1] and None not in b3[0]
    print("B3 links and task registry verified:", count)


def check_results():
    pairs = rows(D / "contrast/pairs.csv")
    assert len(pairs) == 450
    assert (
        sum(int(r["verified_exploration_segments"]) for r in pairs if r["panel"] == "hold") == 4800
    )
    for mode, expected in [("base", (639, 371, 0, 3)), ("local", (883, 555, 1, 7))]:
        d = D / ("hold-" + mode) / "scores"
        results = rows(d / "discoveries.csv")
        assert len(results) == 300
        assert sum(int(q["censored"] or 0) for q in results) == 210
        assert all(not q["first_steps"] and not q["first_cpu_s"] for q in results)
        assert all(int(q["raw_match"]) == int(q["geometric_tails"]) == 0 for q in results)
        assert sum(int(q["geometric_frames"]) for q in results) == 2
        counts = [sum(int(q[k] or 0) for q in results) for k in ("nominated", "both_pass", "alert")]
        eligible = sum(
            int(q["exact_B_eligible"])
            for q in rows(d / "reference_gate.csv")
            if q["kind"] == "positive"
        )
        assert tuple(counts + [eligible]) == expected
    stress = rows(D / "stress/costs.csv")
    assert len(stress) == 40 and not any(int(q["every_window"]) for q in stress)
    t08 = [q for q in stress if q["run"].startswith("t08")]
    assert len(t08) == 8 and [
        sum(int(q[k]) for q in t08) for k in ("pass160", "pass1600", "pass3200")
    ] == [5, 0, 0]
    assert len(rows(D / "a1/costs.csv")) == 330 and len(rows(D / "a1/receipts.csv")) == 30
    assert "Matched original decisions" in (D / "a1.log").read_text()
    a = rows(A / "scores/handoff.csv")
    support = [r for r in a if r["status"] == "supported"]
    assert len(a) == 48 and len(support) == 4 and sum(r["status"] == "unknown" for r in a) == 6
    assert {(q["site"], q["state"]) for q in support if int(q["arrivals"]) >= 2} == {
        ("5", "-60"),
        ("30", "180"),
    }
    assert all(int(q["revisits"]) == 0 for q in a)
    assert len(rows(A / "scores/targets.csv")) == 200
    assert len(rows(A / "scores/visits.csv")) == 288
    assert sum(int(q["censored"]) for q in rows(A / "scores/discoveries.csv")) == 15
    for q in rows(A / "frontier/index.csv"):
        assert hashlib.sha256((A / "frontier" / q["file"]).read_bytes()).hexdigest() == q["sha256"]
    for p in (
        A / "scores",
        D / "hold-local/scores",
        D / "hold-base/scores",
        D / "dev-local/scores",
    ):
        for filename, digest in json.loads((p / "audit.json").read_text())["tables"].items():
            assert hashlib.sha256((p / filename).read_bytes()).hexdigest() == digest
    audit = V / "atomic/audit"
    shots = rows(audit / "resimulation.csv") + rows(audit / "remaining.csv")
    assert len({r["trial"] for r in shots}) == 20
    assert all(
        r[k] == "1"
        for r in shots
        for k in (
            "frames_exact",
            "initial_exact",
            "energy_exact",
            "final_v_exact",
            "segments.csv_exact",
            "challenges.csv_exact",
        )
    )
    roots = rows(audit / "roots.csv")
    assert (
        len(roots) == 16
        and sum(r["center_set_this_angle"] == r["other_set_this_angle"] == "1" for r in roots) == 15
    )
    geometry = rows(audit / "geometry.csv")
    assert sum(int(r["frames"]) for r in geometry) == 6072
    assert not any(int(r["all_under_010"]) + int(r["heavy_under_020"]) for r in geometry)
    stages = rows(V / "contacts/results/2026-12-29/r01/segments.csv")
    assert len(stages) == 360
    explore = [q for q in stages if q["kind"] == "explore"]
    assert len(explore) == 240 and sum(int(r["last"]) >= 3 for r in explore) == 5
    assert all(int(r["stable"]) < 3 for r in explore)
    follow = rows(V / "contacts/longer/results/2026-12-29/r01/audit/shots.csv")
    assert len(follow) == 8 and all(int(r["matched"]) == 0 for r in follow)
    print("Global counts, censoring, budgets, replays and local handoff verified")


if __name__ == "__main__":
    check_links()
    check_results()
