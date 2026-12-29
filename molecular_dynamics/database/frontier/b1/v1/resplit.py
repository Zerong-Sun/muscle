"""Exploratory check after freeze: change only which two replicas are fitted."""

import argparse
import json
from itertools import combinations
from pathlib import Path

import experiment
import modes
import numpy as np
import reproduce
import run


def stress(folder):
    reproduce.integrity()
    start = experiment.clock()
    out = folder / "04-resplit"
    out.mkdir(exist_ok=False)
    cfg = json.loads(run.CONFIG.read_text())
    original = folder / "03-md"
    rows, life, times = [], [], []
    with np.load(original / "projections.npz") as frozen:
        for name, ids, data, _names in run.actual():
            for pair in combinations(range(len(ids)), 2):
                begin = experiment.clock()
                held = [i for i in range(len(ids)) if i not in pair]
                index = [*pair, *held]
                panel = {k: value[index] for k, value in data.items()}
                main, checks, _, rejected, unstable = experiment.condition(panel, cfg)
                match = pair == (0, 1)
                if match:
                    np.testing.assert_array_equal(main["labels"], frozen[name + "_labels"])
                    np.testing.assert_allclose(main["q"], frozen[name + "_q"], atol=1e-9)
                key = dict(
                    case=name, fit="|".join(map(str, pair)), held_out="|".join(map(str, held))
                )
                by_name = {v["variant"]: v for v in checks}
                rows.append(
                    dict(
                        **key,
                        original=match,
                        primary=checks[0]["passed"],
                        passes_all=not rejected and not unstable,
                        failures=checks[0]["failures"],
                        rejected="|".join(rejected),
                        unstable="|".join(unstable),
                        rho=checks[0]["mean_rho"],
                        iou_contacts=by_name["contacts"]["iou"],
                        lag8_failures=by_name["lag8"]["failures"],
                    )
                )
                times.append(dict(**key, **experiment.duration(begin)))
            # Provide state-level diagnostics for each original perturbation, including failures.
            for variant, changes in {"primary": {}, **cfg["sensitivity"]}.items():
                spec = cfg["primary"] | changes
                dt = spec["stride"]
                x = data[spec["feature"]][:, ::dt]
                model = modes.fit(
                    x[:2], spec["method"], spec["lag"] // dt, cfg["rank"], cfg["ridge"]
                )
                q = modes.project(x[2:], model)
                labels, _, states, _ = experiment.measure(q, model, spec, cfg)
                primary = frozen[name + "_labels"][:, ::dt]
                # For readable cross-method comparison only, orient by labeled frame agreement.
                same = np.count_nonzero((primary == labels) & (labels >= 0))
                swap = np.count_nonzero((primary >= 0) & (labels >= 0) & (primary != labels))
                for state in states:
                    life.append(
                        dict(
                            case=name,
                            variant=variant,
                            unit="ns",
                            matched_to=state["state"] ^ int(swap > same),
                            **state,
                        )
                    )
    run.write_csv(out / "splits.csv", rows)
    run.write_csv(out / "perturbations.csv", life)
    run.write_csv(out / "costs.csv", times)
    run.write_json(
        out / "log.json",
        dict(
            exploratory=True,
            code=run.digest(Path(__file__)),
            source=run.digest(original / "freeze.json"),
            files={f.name: run.digest(f) for f in sorted(out.iterdir())},
            gpu_hours=0,
            **experiment.duration(start),
        ),
    )
    print("split sensitivity", sum(v["passes_all"] for v in rows), "/", len(rows))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("folder", type=Path)
    stress(cli.parse_args().folder)
