"""Rejudge frozen arrays with the original scorer. Handle an empty secondary CSV."""

import csv
import json
import shutil
import sys
import tempfile
from pathlib import Path

from holdout import LOCK, PACK, TRIAL, files, verify_predictions
from run import RESULT, build, judge_runs, score, sha

DEV = RESULT / "dev-compact"
HEADER = (DEV / "compact/frontier.csv").read_text().splitlines()[0]
assert HEADER.startswith("case,arm,run,node,root,origin,raw_index,seed,")
# v1.export calls table(out, []) when all double checks failed. In that sole case
# write a header instead. Do not intercept exceptions inside any scoring routine.
original = "export(run,panel,run/'frontier.csv')"
assert judge_runs.CODE.count(original) == 1
judge_runs.CODE = judge_runs.CODE.replace(
    original,
    f"""
import csv
with (run/'scores/discoveries.csv').open() as stream:
    trials = list(csv.DictReader(stream))
assert trials
if any(int(r["both_pass"]) for r in trials):
    {original}
else:
    with (run/'frontier.csv').open('x') as f:
        print({HEADER!r}, file=f)
""",
)


def replay(source, panel, methods, lock, complete=False):
    with tempfile.TemporaryDirectory() as t:
        folder = Path(t)
        shutil.copyfile(source / "receipts.json", folder / "receipts.json")
        for m in methods:
            shutil.copytree(
                source / m,
                folder / m,
                ignore=shutil.ignore_patterns("scores", "diagnostic", "frontier.csv"),
            )
        score(panel, folder, methods, lock)
        for m in methods:
            for p in (folder / m).rglob("*"):
                if not p.is_file():
                    continue
                dest = source / p.relative_to(folder)
                if complete and (
                    not dest.exists() or (p.name == "frontier.csv" and dest.stat().st_size == 0)
                ):
                    dest.parent.mkdir(exist_ok=True, parents=True)
                    shutil.copyfile(p, dest)
                if p.suffix == ".csv":
                    assert sha(p) == sha(dest), dest
            print(m, "verified all scoring and diagnostic CSVs")


if __name__ == "__main__":
    cfg = json.loads(LOCK.read_text())
    assert files(cfg["primary"]) == cfg["files"]
    verify_predictions(cfg)
    assert sha(PACK / "seal.sha256") == cfg["reserve"]
    replay(TRIAL, PACK, cfg["methods"], sha(LOCK), sys.argv[1:] == ["complete"])
    with tempfile.TemporaryDirectory() as tmp:
        panel = Path(tmp) / "regression"
        build(panel)
        replay(DEV, panel, ["compact"], sha(panel / "seal.sha256"))
