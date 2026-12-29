"""Independent noise check. No fitting or formal draws."""

import sys
from pathlib import Path

import numpy as np
from c3_score import residual
from c3_shared import AGES, table, timer
from c3_world import WORLDS, law, validation
from design import EARLY, TEST, TIMES
from measure import supremum
from process import analytic


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    stats = []
    for world in WORLDS:
        for rep in range(8):
            with timer(out, "reference", world, rep):
                ctx, rates, cuts = law(world, rep, True)
                pred = dict(rates=rates, cuts=cuts, **analytic(rates, cuts, ctx, TIMES, EARLY))
                raw = validation(world, rep, "calibration", True)
                sup, cif = supremum(
                    pred, raw["wait"].reshape(-1, TEST), raw["dest"].reshape(-1, TEST)
                )
                stats.append(dict(world=world, repeat=rep, age=0, sup=sup, cif=cif))
                for age in AGES[1:]:
                    err = residual(pred, raw, age)
                    stats.append(
                        dict(
                            world=world,
                            repeat=rep,
                            age=age,
                            sup=err["survival"].max(),
                            cif=err["cif"].max(),
                        )
                    )
    table(out / "noise.csv", stats)
    for name in ("sup", "cif"):
        print(name, np.max([r[name] for r in stats]))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
