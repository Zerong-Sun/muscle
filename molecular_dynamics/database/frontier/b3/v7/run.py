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
RESULT = HERE / "results/2026-12-31"
sys.path.insert(0, str(V6))
from trial import checked, stage, judge_runs, write, public

sha = stage.sha


def build(panel):
    """Assemble released cases without changing the original scoring code."""
    ids = ["n01", "n02", "n03", "n04", "n05", "a05"]
    for side in ("public", "sealed"):
        (panel / side).mkdir(parents=True)
        for key in ids:
            src = B / "v4/additional" if key == "a05" else V6 / "exam"
            name = key + ".npy"
            shutil.copyfile(src / side / name, panel / side / name)
    source = (V6 / "exam/judge.py").read_text()
    (panel / "judge.py").write_text(
        re.sub("if case_id not in .*:", f"if case_id not in {tuple(ids)!r}:", source)
    )
    seal = "".join(f"{sha(p)}  {p.relative_to(panel)}\n" for p in sorted(panel.rglob("*")) if p.is_file())
    (panel / "seal.sha256").write_text(seal)


def staged(method):
    return "shear" if method == "shear" else "../v7/" + method


def predict(folder, out, methods, lock):
    checked()
    out.mkdir(parents=True, exist_ok=False)
    stage.PANELS["public_only"] = folder.resolve()
    for m in methods:
        stage.run("public_only", staged(m), out / m)
    write(out / "receipts.json", dict(when=datetime.now().astimezone().isoformat(),
          lock=lock, inputs=public(folder), hashes={m: sha(out / m / "freeze.json") for m in methods}))


def score(folder, out, methods, lock):
    checked()
    receipt = json.loads((out / "receipts.json").read_text())
    assert receipt["inputs"] == public(folder) and receipt["lock"] == lock
    assert receipt["hashes"] == {m: sha(out / m / "freeze.json") for m in methods}
    stage.PANELS["review"] = folder.resolve()
    for m in methods:
        judge_runs.judge("review", staged(m), out / m, receipt["hashes"][m], sha(folder / "seal.sha256"))


def regression(method):
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "regression"
        build(p)
        out = RESULT / ("dev-" + method)
        lock = sha(p / "seal.sha256")
        predict(p, out, [method], lock)
        score(p, out, [method], lock)


if __name__ == "__main__":
    regression(sys.argv[1])
