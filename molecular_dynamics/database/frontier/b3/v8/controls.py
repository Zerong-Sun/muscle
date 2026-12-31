"""Post-blind development check of opening on four *old* controls only."""

import tempfile
from pathlib import Path
from replay import replay
from run import RESULT, build, predict, score, sha
import sys


def panel_at(panel):
    build(panel)
    for side in ["public", "sealed"]:
        for key in ["r02", "n01", "n02", "n05"]:
            (panel / side / (key + ".npy")).unlink()
    files = sorted(p for p in panel.rglob("*") if p.is_file() and p.name != "seal.sha256")
    (panel / "seal.sha256").write_text(
        "".join(f"{sha(p)}  {p.relative_to(panel)}\n" for p in files)
    )
    return sha(panel / "seal.sha256")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        panel = Path(tmp) / "regression"
        lock = panel_at(panel)
        root = RESULT / "controls"
        if sys.argv[1] == "predict":
            predict(panel, root, ["opening"], lock)
            score(panel, root, ["opening"], lock)
        elif sys.argv[1] == "verify":
            replay(root, panel, ["opening"], lock)
        else:
            raise ValueError(sys.argv[1])
