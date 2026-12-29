"""Score a new replay against one of the three sealed panels in a fresh output path."""

import argparse
import json
from pathlib import Path

from collect import PANELS, ROOT
from evaluate import score
from search import HERE

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", choices=list(PANELS))
    parser.add_argument("run", type=Path, help="frozen search directory")
    parser.add_argument("receipt", help="SHA-256 of freeze.json, recorded at search completion")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    audit = json.loads((ROOT / args.panel / "scores/audit.json").read_text())
    score(args.run, HERE / PANELS[args.panel], args.out, args.receipt, audit["seal"])
