"""Check the second-round decisions, independent audits and versioned manifests."""

import argparse
import json
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from d2.v2.independent import paired
from d3.v2.independent import matched
from round2 import TRACKS, run
from study import BASE, digest, read


def get(t, name):
    return read(BASE / t / "v2/results/2026-12-30/r03" / f"{name}.csv")


def check_data():
    for t in TRACKS:
        root = BASE / t / "v2"
        for line in (root / "SHA256SUMS").read_text().splitlines():
            sha, p = line.split("  ", 1)
            assert digest(root / p) == sha, p
    truth = get("d2", "cases")
    assert len(truth) == 1536 and not any(
        int(r["called"]) for r in truth if not int(r["positive"])
    )
    for level in ["0", "1"]:
        hits = Counter(
            r["arm"] for r in truth if r["level"] == level and int(r["called"])
        )
        assert hits["uniform"] > max(hits[k] for k in ["fixed64", "bayes", "value"])
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        paired.calculate(root)
        assert digest(root / "paired.csv") == digest(paired.HERE / "paired.csv")
        matched.fit(root)
        matched.score(root)
        assert digest(root / "heldout.csv") == digest(matched.HERE / "heldout.csv")
        assert len(read(root / "direct.csv")) == 56
    curves = get("d3", "curve")
    g = Counter()
    for i in range(0, len(curves), 3):
        x = curves[i : i + 3]
        if max(float(r["upper3"]) for r in x) < 0:
            g[x[0]["arm"]] += 1
    assert g == {"drop_transition": 4, "drop_return": 4}
    assert len(get("d3", "flips")) == 100
    d = get("d4", "design_eval")
    assert {
        m: round(sum(10 * float(r["accuracy"]) for r in d if r["arm"] == m))
        for m in ["sequence", "contact", "exposure", "crossings"]
    } == dict(sequence=109, contact=109, exposure=94, crossings=95)
    peaks = get("d4", "peaks")
    assert (
        sum(
            int(r["correct"] or 0)
            for r in peaks
            if r["method"] == "interval" and r["robust"] == "1"
        )
        == 4
    )
    a = get("e2", "acceptance")
    strict = {(r["model"], r["atoms"], r["rep"]): r for r in a if r["arm"] == "strict"}
    assert len(strict) == 48
    for r in a:
        if r["arm"] == "threaded":
            b = strict[r["model"], r["atoms"], r["rep"]]
            assert all(
                b[k] == r[k]
                for k in (
                    "seed",
                    "xyz_digest",
                    "joint",
                    "first",
                    "corr",
                    "joint_xyz",
                    "target_calls",
                )
            )
    for r in get("e2", "curve"):
        assert (max(float(r[k + "_upper"]) for k in ["tv", "ks", "lag"]) <= 0.05) == (
            r["arm"] != "end_only"
        )
        if r["arm"] == "threaded":
            assert min(float(r["timing_" + k + "_lo"]) for k in ["wall", "cpu"]) > 0
    gates = {r["q"] for r in get("e3", "gate") if r["open"] == "1"}
    assert gates == {"0.2", "0.35"}
    for r in get("e3", "summary"):
        if r["q"] in gates:
            assert (r["pass"] == "1") == (r["arm"] != "outcome_dependent")
    a, b, c, d = get("e4", "summary")
    assert int(a["payload"]) < int(b["payload"]) and int(c["payload"]) > int(
        d["payload"]
    )
    assert (int(b["events"]), int(d["events"]), int(d["over20"])) == (48, 7974, 399)
    assert all(float(r["upper2"]) < 0.02 for r in get("e4", "limits"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--repeat", action="store_true")
    parser.add_argument("--database", type=Path)
    args = parser.parse_args()
    if args.database:
        from d4.v2.audit import audit

        assert audit(args.database) == json.loads(
            (BASE / "d4/v2/coverage.json").read_text()
        )
    for t in TRACKS:
        run(t, "repeat" if args.repeat else "verify", "r03")
    check_data()
    print("All six decisions and independent calculations matched.")
