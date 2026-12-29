"""Independent 10 ps check of X02's fastest arm. Preserve the original batch worker."""
import json
import sys
from pathlib import Path

import batch

CFG = dict(batch.CONFIG["X03"], seed=45101, arms=["cold", "async", "parallel"])
batch.CONFIG["X05"] = CFG


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        assert sys.argv[3] == "X05"
        batch.work(Path(sys.argv[2]), "X05", json.loads(sys.argv[4]))
    else:
        out, thermal, build, frozen = [Path(p).resolve() for p in sys.argv[1:]]
        batch.__file__ = str(batch.ROOT / "x05.py")
        batch.main("X05", out, thermal, build, frozen)
        (out / "extension.json").write_text(
            json.dumps(dict(config=CFG, source=batch.digest(Path(__file__))), indent=2) + "\n"
        )
