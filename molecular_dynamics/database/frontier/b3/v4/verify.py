"""Replay only the inert arrays, check every lock and compare against the recorded outputs."""

import json
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from alerts import save as replay_alerts
from contacts import review
from judge_runs import collect, judge
from report import ARCHIVE, D, batches, gather, read
from stage import HERE, PANELS, sha

PROTOCOL = "65f172a52528e452429da49ecc93bba2e491a9234347fdbece24bc28825e2ff2"
FIRST = "b0d447adda108bfce9b98619157eb18a01d26f51d72151056682324f56fe0646"


def check(p):
    return json.loads(p.read_text())


def verify_lock(split):
    assert sha(HERE / "protocol.json") == PROTOCOL
    protocol = check(HERE / "protocol.json")
    for name, digest in protocol["files"].items():
        assert sha(HERE / name) == digest, name
    folder = D / split
    receipt = check(folder / "receipts.json")
    assert receipt["protocol"] == PROTOCOL
    if split == "blind":
        assert sha(folder / "receipts.json") == FIRST
        assert receipt["panels"] == protocol["panels"]
    else:
        assert list(receipt["panels"]) == ["additional"]
        assert all(receipt[k] == v for k, v in check(folder / "start.json").items())
    assert receipt["search"] == collect(folder, receipt["panels"], protocol["methods"])
    for p, seal in receipt["panels"].items():
        assert sha(PANELS[p] / "seal.sha256") == seal


def replay(args):
    split, p, m, run = args
    audit = check(run / "scores/audit.json")
    with tempfile.TemporaryDirectory() as td:
        scratch = Path(td) / run.name
        scratch.mkdir()
        for name in ["freeze.json", "costs.csv", "rounds.csv", "segments.csv", "predictions"]:
            (scratch / name).symlink_to(run / name)
        judge(p, m, scratch, audit["receipt"], audit["seal"])
        for name, digest in audit["tables"].items():
            assert sha(scratch / "scores" / name) == digest == sha(run / "scores" / name), (
                run,
                name,
            )
        for table in [scratch / "frontier.csv", *(scratch / "diagnostic").glob("*.csv")]:
            assert sha(table) == sha(run / table.relative_to(scratch)), (run, table)
    return len(read(run / "costs.csv"))


def replay_group(splits):
    for name in splits:
        if name != "development":
            verify_lock(name)
    fixed = {}
    items = [b for b in batches() if b[0] in splits]
    for _, p, _m, run in sorted(items, key=lambda x: x[2] != "selective"):
        tables = {
            x["path"]: x["sha256"]
            for x in read(run / "rounds.csv")
            if x["arm"] not in ["direct", "hybrid"]
        }
        assert tables and fixed.setdefault(p, tables) == tables, run
        rows = read(run / "costs.csv")
        assert all(int(r["steps"]) == 5120 for r in rows)
        if p in ["replicas", "crystal", "additional"]:
            assert len(rows) == len(check(run / "freeze.json")["inputs"]) * 30
    with ThreadPoolExecutor(3) as pool:
        count = sum(pool.map(replay, items))
    print(
        "Replayed runs",
        count,
        "including",
        sum(len(read(run / "costs.csv")) for _, _, _, run in items if run in ARCHIVE.values()),
        "historical runs",
    )
    return count


def compare_files(scratch, archived):
    def manifest(p):
        return {f.name: sha(f) for f in p.iterdir() if f.is_file()}

    assert manifest(scratch) == manifest(archived), archived


def validate_all():
    splits = ["development", "blind"] + (["extension"] if (D / "extension").exists() else [])
    count = replay_group(splits)
    for split in splits[1:]:
        expect = set(check(D / split / "receipts.json")["search"])
        assert {r.name for s, p, m, r in batches() if s == split} == expect
    with tempfile.TemporaryDirectory() as td:
        scratch = Path(td) / "combined"
        gather(scratch)
        replay_alerts(Path(td) / "alerts.csv")
        assert sha(Path(td) / "alerts.csv") == sha(D / "alerts.csv")
        compare_files(scratch, D / "combined")
        review(Path(td) / "review")
        compare_files(Path(td) / "review", D / "review")
        summary = read(scratch / "summary.csv")
        assert sum(int(x["runs"]) for x in summary) == count
        assert sum(int(x["runs"]) for x in summary if int(x["reused"])) == 870
        assert sum(int(x["runs"]) for x in summary if x["split"] == "blind") == 810
        rows = read(scratch / "discoveries.csv")
        dev = [r for r in rows if r["method"] == "shear" and r["split"] == "development"]
        assert count == 3810
        unseen = [r for r in rows if r["split"] != "development"]
        assert not any(int(r["confirmed"] or 0) for r in unseen)
        assert sum(r["alert"] == "1" and r["method"] == "shear" for r in unseen) == 12
        assert {r["case"] for r in unseen if r["alert"] == "1"} == {"a05"}
        assert (
            sha(D / "extension/receipts.json")
            == "50b9c630a6b3489a8694e53273c5a061b66e610385f8d5bb80889235317d4142"
        )
        hits = [r for r in dev if r["confirmed"] == "1"]
        assert {r["run"] for r in hits if r["case"] == "h02"} == {
            "h02_31902_direct",
            "h02_31906_direct",
        }
        assert len(hits) == 8 and all(r["alert"] != "1" for r in dev)
        points = [r for r in read(scratch / "diversity.csv") if r["split"] == "development"]
        for m, n in (("selective", 144), ("shear", 0)):
            assert sum(int(x["near_points"]) for x in points if x["method"] == m) == n
        models = read(scratch / "models.csv")
        assert len(models) == 15 * len(list(scratch.glob("*.pdb")))
        for r in models:
            if (
                r["role"] in ("root1", "root2")
                and r["method"] == "shear"
                and r["run"].startswith("h02_")
            ):
                assert r["match_B"] == "0" and float(r["rms_center_nm"]) > 0.10
        for f in scratch.glob("*.pdb"):
            data = f.read_text().splitlines()
            assert sum(x.startswith("MODEL ") for x in data) == 15
            assert sum(x.startswith("ATOM ") for x in data) % 15 == 0
        print("Verified ledgers, diversity, snapshots, and contact history")


if __name__ == "__main__":
    validate_all()
