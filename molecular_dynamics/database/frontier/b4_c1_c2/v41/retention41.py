"""Post-hoc failure localization. Count each contact once per accepted proposal."""

import sys
from pathlib import Path

import numpy as np
import score41 as sc


def diagnostics(root):
    a = sc.s.a
    output = []
    pairs = sc.s.t.tr.f.geometry(sc.NAME)[2]
    for version, base in [(40, sc.HERE.parent / "v40/results"), (41, root)]:
        logs = a.read(base / sc.NAME / "ledger.json")["records"]
        with np.load(base / sc.NAME / "trial.npz") as z:
            d = a.ref.dist(z["paths"][:, 1, -3:], pairs)
        for k in (0, 1):
            idx = [i for i, r in enumerate(logs) if r["take"] and r["k"] == k]
            ok = d[idx] < 0.77 if k == 0 else d[idx] >= 0.83
            counts = ok.all(1).sum(0)
            for j, (i0, i1) in enumerate(pairs + 1):
                output.append(
                    dict(
                        version=version,
                        k=k,
                        pair=f"{i0}-{i1}",
                        accepted=len(idx),
                        all_three_pass_this_pair=counts[j],
                        miss=len(idx) - counts[j],
                    )
                )
    return output


if __name__ == "__main__":
    root = Path(sys.argv[1])
    sc.s.a.save(root / "diagnostics.csv", diagnostics(root))
