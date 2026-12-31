"""Release hashes and aggregate rejection counts only."""

from collections import Counter
from pathlib import Path
from catalog import *
from run import public, write as save

root = Path(sys.argv[1])
save(
    HERE / "locks.json",
    dict(
        exam=digest(root / "exam/seal.sha256"),
        reserve=digest(root / "reserve/seal.sha256"),
        inputs=public(root / "exam"),
    ),
)
counts = Counter((r["goal"], r["reason"]) for r in table(root / "screen.csv"))
write(
    HERE / "screen.csv", [dict(goal=g, reason=r, count=n) for (g, r), n in sorted(counts.items())]
)
