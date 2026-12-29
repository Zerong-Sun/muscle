"""Verify locks, replay frozen nominations offline, and regenerate all v3 tables."""

import json
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from domain_run import PROTOCOL
from judge_runs import collect, judge
from report import ARCHIVE, D, batches, gather, read
from review import review
from stage import HERE, PANELS, sha


def check(p):
    return json.loads(p.read_text())


def verify_lock(extension):
    assert sha(HERE / "protocol.json") == PROTOCOL
    protocol = check(HERE / "protocol.json")
    for name, digest in protocol["files"].items():
        assert sha(HERE / name) == digest, name
    for split in ["blind"] + (["extension"] if extension else []):
        folder = D / split
        receipt = check(folder / "receipts.json")
        assert receipt["protocol"] == PROTOCOL
        if split == "blind":
            assert (
                sha(folder / "receipts.json")
                == "27a34e0a351873f8c4c2eaffd91753de626c89076ba35655243d2af47bdbf869"
            )
            assert receipt["panels"] == protocol["panels"]
        else:
            assert (
                sha(folder / "receipts.json")
                == "a1206391606fa1267b8ae4049c42d992bd1be74d71dce5f006351ef06db4d93a"
            )
            assert receipt["plan"] == sha(HERE / "DOMAIN_PLAN.md")
            assert receipt["runner"] == sha(HERE / "domain_run.py")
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


def verify(extension=True):
    verify_lock(extension)
    fixed = {}
    items = list(batches(extension))
    for _, p, _m, run in sorted(items, key=lambda x: x[2] != "base"):
        tables = {
            x["path"]: x["sha256"]
            for x in read(run / "rounds.csv")
            if x["arm"] not in ["direct", "hybrid"]
        }
        assert tables and fixed.setdefault(p, tables) == tables, run
    with ThreadPoolExecutor(3) as pool:
        count = sum(pool.map(replay, items))
    print(
        "Verified scores and unchanged branches",
        count,
        "including",
        sum(len(read(d / "costs.csv")) for d in ARCHIVE.values()),
        "historical runs",
    )
    if extension:
        with tempfile.TemporaryDirectory() as td:
            scratch = Path(td) / "combined"
            gather(scratch)

            def manifest(p):
                return {f.name: sha(f) for f in p.iterdir() if f.is_file()}

            assert manifest(scratch) == manifest(D / "combined")
            review(Path(td) / "review")
            assert manifest(Path(td) / "review") == manifest(D / "review")
            rows = read(scratch / "summary.csv")
            assert count == 3690 and len(rows) == 19
            assert sum(int(x["runs"]) for x in rows if x["reused"] == "0") == 3150
            assert {x["cases_found"] for x in rows if int(x["confirmed"])} == {"t10"}
            new = [x for x in rows if x["split"] != "development"]
            assert all(int(x["confirmed"]) == 0 for x in new)
            assert [
                (x["method"], x["cases_alerted"], int(x["alert"])) for x in new if int(x["alert"])
            ] == [("adaptive", "h04", 11)]
            tails = read(scratch / "tails.csv")
            assert len([x for x in tails if x["split"] == "blind"]) == 46
            frames = read(D / "review/frames.csv")
            assert len(frames) == 63
            assert [int(x["contact_changes"]) for x in frames if x["split"] == "extension"] == [
                18,
                15,
                11,
                2,
                1,
                1,
                10,
                6,
                4,
            ]
            for f in scratch.glob("*.pdb"):
                data = f.read_text().splitlines()
                assert sum(x.startswith("MODEL ") for x in data) == 15
                assert sum(x.startswith("ATOM ") for x in data) == 332 * 15
            for method in ("base", "modes", "response", "block", "radial", "adaptive", "selective"):
                source = HERE / (
                    "../v1/policy.py" if method == "base" else method + "/generator.py"
                )
                assert {x["code"] for x in read(HERE / "development" / (method + ".csv"))} == {
                    sha(source)
                }
        print("Rebuilt all combined tables, gate reviews and snapshots")


if __name__ == "__main__":
    verify()
