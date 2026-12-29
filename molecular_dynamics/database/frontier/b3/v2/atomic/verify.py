"""Check integrity, read all coordinates back, reconstruct submissions, then rescore."""

import json
import tempfile
from pathlib import Path

from evidence import collect, guard
from score import score
from search_atomic import sha

HERE = Path(__file__).resolve().parent
D = HERE / "results/2026-12-29"


def verify():
    saved = json.loads((D / "scores/audit.json").read_text())
    guard(D / "production", D / "predictions", saved["prediction"])
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        collect(D / "production", tmp / "predictions", sha(D / "production/freeze.json"))
        assert sha(tmp / "predictions/freeze.json") == saved["prediction"]
        for name in ("production", "returns", "extended"):
            (tmp / name).symlink_to(D / name)
        score(tmp, tmp / "scores", saved["prediction"], saved["extra"], saved["returns"])
        assert sha(HERE / "score.py") == saved["code"]
        for name, d in saved["tables"].items():
            assert sha(tmp / "scores" / name) == d == sha(D / "scores" / name)
        altered = tmp / "predictions" / "trials.csv"
        altered.write_bytes(altered.read_bytes() + b"x")
        try:
            guard(D / "production", tmp / "predictions", saved["prediction"])
        except ValueError:
            pass
        else:
            raise AssertionError("tampered prediction not rejected")
    print("360 segments, submissions, 7 score tables and corruption control passed")


if __name__ == "__main__":
    verify()
