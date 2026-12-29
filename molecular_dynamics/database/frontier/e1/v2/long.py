"""L01 and L02. Extend each S05 initial state to 1 ns, with the same readout every 0.5 ps."""
import json
from pathlib import Path
import sys
import subprocess

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v1"))
import explicit
from campaign import digest

if __name__ == "__main__":
    explicit.LONG_PS = 1000
    if sys.argv[1] == "worker":
        explicit.worker(Path(sys.argv[2]), sys.argv[3], list(map(int, sys.argv[4:])))
    else:
        seed = int(sys.argv[1])
        assert seed in explicit.LONG_SEEDS
        explicit.LONG_SEEDS = (seed,)
        args = [Path(x).resolve() for x in sys.argv[2:]]
        # Keep S05's original parent/child accounting but dispatch the 1 ns worker.
        explicit.__file__ = str(HERE / "long.py")
        explicit.main("S05", *args)
        (args[0] / "extension.json").write_text(json.dumps(dict(
            seed=seed, duration_ps=1000, stride_ps=0.5, stage=f"L0{seed//101}",
            source_sha256=digest(HERE / "long.py"), use="physics only",
        ), indent=2) + "\n")
