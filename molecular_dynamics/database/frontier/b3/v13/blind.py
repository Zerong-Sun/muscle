"""Enforce the pre-registered order. No answer is needed to verify predictions."""

import csv
import json
import shutil
import sys
from pathlib import Path
from run import HERE, B, V6, RESULT, checked, stage, sha, public, predict, score, write

PROTOCOL = HERE / "protocol.json"
LOCKS = HERE / "locks.json"
LOCK = json.loads(LOCKS.read_text())
TRIAL = RESULT / "blind"
PACK = HERE / "exam"


def hashes(method):
    checked()
    sources = [
        HERE / k
        for k in [
            "blind.py",
            "PLAN.md",
            "run.py",
            "panel.py",
            "locks.json",
            "reserve.fernet",
            "selection.csv",
            "audit.py",
            "select_method.py",
            "joint.py",
            "catalog.csv",
            "supplement.csv",
            "EXTRA.md",
            "amplitude.py",
            "initial.txt",
            "screen.txt",
            "fetch-extra.csv",
            "fetch000.csv",
            "split.py",
            "split.csv",
            "raw.py",
        ]
    ]
    from run import staged

    sources.append((B / "v4" / staged(method) / "generator.py").resolve())
    sources += [V6 / "trial.py", B / "v4/protocol.json", B / "v7/compact/generator.py"]
    sources += [
        B / "v1" / n for n in ["evaluate.py", "diagnostic.py", "frontier.py", "readback.py"]
    ]
    return {str(p.relative_to(B)): sha(p) for p in sources}


def freeze(method):
    from select_method import winner
    from split import TEST

    assert method == winner(HERE / "selection.csv")
    folder = RESULT / ("dev-" + method) / method
    with (folder / "scores/discoveries.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    assert len(rows) == 480 and all(int(r["exposure_steps"]) == 5120 for r in rows)
    assert {r["case"] for r in rows if r["kind"] == "control"} == {
        "r01",
        "a05",
        "n03",
        "n04",
        "p01",
        "p02",
        "p03",
    }
    assert not any(int(r["alert"] or 0) for r in rows)
    for m in (method, "compact"):
        with (RESULT / ("transfer-" + m) / m / "scores/discoveries.csv").open() as fp:
            check = list(csv.DictReader(fp))
        assert len(check) == 750 and not any(int(r["alert"] or 0) for r in check)
        assert {r["case"] for r in check} == set(TEST)
    write(
        PROTOCOL,
        dict(
            primary=method,
            methods=[method, "compact"],
            files=hashes(method),
            regression=sha(folder / "scores/discoveries.csv"),
            exam=LOCK["exam"],
        ),
    )


def verify(cfg):
    receipt = json.loads((TRIAL / "receipts.json").read_text())
    assert receipt["lock"] == sha(PROTOCOL)
    assert receipt["inputs"] == LOCK["inputs"] and len(receipt["inputs"]) == 7
    assert receipt["hashes"] == {m: sha(TRIAL / m / "freeze.json") for m in cfg["methods"]}
    for m in cfg["methods"]:
        path = TRIAL / m
        info = json.loads((path / "freeze.json").read_text())
        assert info["inputs"] == LOCK["inputs"]
        for name, digest in info["tables"].items():
            assert sha(path / name) == digest
        with (path / "rounds.csv").open() as f:
            rounds = list(csv.DictReader(f))
        assert len(rounds) == 840
        for r in rounds:
            assert sha(path / "predictions" / r["path"]) == r["sha256"]
        with (path / "costs.csv").open() as f:
            costs = list(csv.DictReader(f))
        assert len(costs) == 210 and all(int(r["steps"]) == 5120 for r in costs)


def main(op, arg):
    if op == "freeze":
        return freeze(arg)
    cfg = json.loads(PROTOCOL.read_text())
    assert cfg["files"] == hashes(cfg["primary"])
    assert cfg["exam"] == LOCK["exam"]
    if op == "predict":
        assert not PACK.exists()
        path = Path(arg)
        assert public(path) == LOCK["inputs"]
        predict(path, TRIAL, cfg["methods"], sha(PROTOCOL))
        verify(cfg)
    elif op == "release":
        verify(cfg)
        path = Path(arg)
        assert sha(path / "seal.sha256") == LOCK["exam"]
        for line in (path / "seal.sha256").read_text().splitlines():
            h, n = line.split(maxsplit=1)
            assert sha(path / n) == h
        shutil.copytree(path, PACK)
        score(PACK, TRIAL, cfg["methods"], sha(PROTOCOL))
    else:
        raise ValueError(op)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
