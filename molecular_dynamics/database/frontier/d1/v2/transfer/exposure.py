"""Post-freeze audit, never a selection criterion. TM-align on the two prepared inputs."""

import json
import sys
from datetime import date
from pathlib import Path

import numpy as np
import tmtools

from ...v1 import panel
from .predict import templates


def compute(out, cache, dest):
    records = []
    summaries = []
    new = json.loads((out / "input/sequences.json").read_text())
    old = templates()
    for d in sorted([*new, *old]):
        pdb = d[:4]
        file = cache / f"{pdb}.json"
        r = json.loads(file.read_text())[pdb][0]
        summaries.append(
            dict(
                domain=d,
                role="test" if d in new else "train",
                first_release=date.fromisoformat(r["release_date"]).isoformat(),
                sha256=panel.sha(file),
                source=f"https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/{pdb}",
            )
        )
    with np.load(out / "input/prepared.npz") as ref:
        for d, seq in new.items():
            for tr, (s, a) in old.items():
                act = tmtools.tm_align(ref[d] * 10, a * 10, seq, s)
                matched = [
                    (u, v) for u, v in zip(act.seqxA, act.seqyA, strict=True) if "-" not in (u, v)
                ]
                records.append(
                    dict(
                        test=d,
                        train=tr,
                        tm_test_length=act.tm_norm_chain1,
                        tm_train_length=act.tm_norm_chain2,
                        rmsd_A=act.rmsd,
                        aligned=len(matched),
                        identity_over_aligned=sum(u == v for u, v in matched) / len(matched),
                        tmtools=tmtools.__version__,
                    )
                )
    dest.mkdir()
    panel.table(dest / "dates.csv", summaries)
    panel.table(dest / "align.csv", records)


if __name__ == "__main__":
    compute(*map(Path, sys.argv[1:]))
