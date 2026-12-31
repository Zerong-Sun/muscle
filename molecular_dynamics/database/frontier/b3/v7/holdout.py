"""Freeze -> issue A only -> predict -> commit receipts -> release -> score."""
import csv
import json
import shutil
import sys
import tempfile
from pathlib import Path

from run import HERE, V6, B, RESULT, sha, checked, predict, public, score, write

LOCK = HERE / "protocol.json"
TRIAL = RESULT / "blind"
PACK = HERE / "reserve"


def files(method):
    checked()
    sources = [HERE / n for n in ["PLAN.md", "run.py", "holdout.py", method + "/generator.py"]]
    sources += [V6 / n for n in ["trial.py", "locks.json", "reserve.py", "reserve.fernet"]]
    sources += [B / "v4/protocol.json"]
    sources += [B / "v1" / name for name in ["evaluate.py", "readback.py", "diagnostic.py", "frontier.py"]]
    return {str(p.relative_to(B)): sha(p) for p in sources}


def freeze(method):
    folder = RESULT / ("dev-" + method) / method
    with (folder / "scores/discoveries.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 180 and all(int(r["exposure_steps"]) == 5120 for r in rows)
    controls = {r["case"] for r in rows if r["kind"] == "control"}
    assert controls == {"a05", "n03", "n04"}
    assert not any(int(r["alert"] or 0) for r in rows)
    assert any(int(r["valid_raw_match"]) for r in rows if r["arm"] == "direct")
    write(LOCK, dict(primary=method, methods=[method,"shear"], files=files(method),
                     regression=sha(folder / "scores/discoveries.csv"),
                     reserve=json.loads((V6 / "locks.json").read_text())["reserve"]))


def verify_predictions(cfg):
    receipt = json.loads((TRIAL / "receipts.json").read_text())
    assert receipt["lock"] == sha(LOCK)
    assert receipt["hashes"] == {m: sha(TRIAL / m / "freeze.json") for m in cfg["methods"]}
    for m in cfg["methods"]:
        folder = TRIAL / m
        meta = json.loads((folder / "freeze.json").read_text())
        assert meta["inputs"] == receipt["inputs"] and len(meta["inputs"]) == 2
        for k, v in meta["tables"].items():
            assert sha(folder / k) == v
        with (folder / "rounds.csv").open() as f:
            rounds = list(csv.DictReader(f))
        assert len(rounds) == 240
        for r in rounds:
            assert sha(folder / "predictions" / r["path"]) == r["sha256"]
        with (folder / "costs.csv").open() as f:
            costs = list(csv.DictReader(f))
        assert len(costs) == 60 and all(int(r["steps"]) == 5120 for r in costs)
    return receipt


def main(op, path):
    if op == "freeze":
        return freeze(path)
    cfg = json.loads(LOCK.read_text())
    assert files(cfg["primary"]) == cfg["files"]
    if op in ("issue", "release"):
        # Custodian uses a separate interpreter. No answers are written to the runner.
        from reserve import check
        if op == "release":
            receipt = verify_predictions(cfg)
        with tempfile.TemporaryDirectory() as t:
            root = Path(t) / "verified"
            check(Path(path), root)
            panel = root / "reserve"
            assert sha(panel / "seal.sha256") == cfg["reserve"]
            if op == "issue":
                assert not TRIAL.exists()
                shutil.copytree(panel / "public", HERE / "issued/public")
            else:
                assert public(panel) == receipt["inputs"]
                shutil.copytree(panel, PACK)
        return
    if op == "predict":
        assert not PACK.exists()
        predict(HERE / "issued", TRIAL, cfg["methods"], sha(LOCK))
        verify_predictions(cfg)
    elif op == "score":
        verify_predictions(cfg)
        assert sha(PACK / "seal.sha256") == cfg["reserve"]
        score(PACK, TRIAL, cfg["methods"], sha(LOCK))
    else:
        raise ValueError(op)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
