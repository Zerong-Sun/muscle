"""Separate development, holdout inference and post-receipt evaluation."""

import json
import re
import shutil
import sys
import tempfile
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
B = HERE.parent
V6 = B / "v6"
RESULT = HERE / "results/2027-01-01"
sys.path.insert(0, str(V6))
from trial import checked, stage, judge_runs, write, public

sha = stage.sha
DEV = B / "v7/results/2026-12-31/dev-compact"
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


def build(panel, transfer=False):
    """Assemble released cases without changing the original scoring code."""
    from split import DEV, TEST

    ids = TEST if transfer else DEV
    for side in ("public", "sealed"):
        (panel / side).mkdir(parents=True)
        for key in ids:
            src = B / "v4/additional" if key == "a05" else V6 / "exam"
            if key.startswith("p"):
                src = B / "v8/exam"
            if key.startswith("q"):
                src = B / "v9/exam"
            if key.startswith("z"):
                src = B / "v10/exam"
            if key.startswith("u"):
                src = B / "v11/exam"
            if key.startswith("w"):
                src = B / "v12/exam"
            name = key + ".npy"
            if key.startswith("r"):
                src = B / "v7/reserve"
            shutil.copyfile(
                src / side / ("n" + name[1:] if key.startswith("r") else name), panel / side / name
            )
    source = (V6 / "exam/judge.py").read_text()
    (panel / "judge.py").write_text(
        re.sub("if case_id not in .*:", f"if case_id not in {tuple(ids)!r}:", source)
    )
    seal = "".join(
        f"{sha(p)}  {p.relative_to(panel)}\n" for p in sorted(panel.rglob("*")) if p.is_file()
    )
    (panel / "seal.sha256").write_text(seal)


def staged(method):
    return (
        "../v7/compact"
        if method == "compact"
        else ("../v11/" if method == "clasp" else "../v12/" if method == "focus" else "../v13/")
        + method
    )


def predict(folder, out, methods, lock):
    checked()
    out.mkdir(parents=True, exist_ok=False)
    stage.PANELS["public_only"] = folder.resolve()
    for m in methods:
        stage.run("public_only", staged(m), out / m)
    write(
        out / "receipts.json",
        dict(
            when=datetime.now().astimezone().isoformat(),
            lock=lock,
            inputs=public(folder),
            hashes={m: sha(out / m / "freeze.json") for m in methods},
        ),
    )


def score(folder, out, methods, lock):
    checked()
    receipt = json.loads((out / "receipts.json").read_text())
    assert receipt["inputs"] == public(folder) and receipt["lock"] == lock
    assert receipt["hashes"] == {m: sha(out / m / "freeze.json") for m in methods}
    stage.PANELS["review"] = folder.resolve()
    for m in methods:
        judge_runs.judge(
            "review", staged(m), out / m, receipt["hashes"][m], sha(folder / "seal.sha256")
        )


def regression(method, transfer=False):
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "regression"
        build(p, transfer)
        out = RESULT / (("transfer-" if transfer else "dev-") + method)
        lock = sha(p / "seal.sha256")
        predict(p, out, [method], lock)
        score(p, out, [method], lock)


if __name__ == "__main__":
    regression(sys.argv[1], sys.argv[2:] == ["transfer"])
