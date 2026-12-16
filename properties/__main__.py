"""Run from the repository root with python -m properties."""

import argparse
import json
from pathlib import Path

from .database import RESIDUAL, Features, build
from .train import MODES, predict, train


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    subs = cli.add_subparsers(dest="action", required=True)
    make = subs.add_parser("build")
    make.add_argument("--source", type=Path)
    make.add_argument("--views", type=Path, default=Path("outputs/alkali-mac-training/views"))
    make.add_argument("--extra", type=Path)
    make.add_argument("--review", type=Path)
    make.add_argument("--db", type=Path, required=True)
    run = subs.add_parser("train")
    run.add_argument("--db", type=Path, required=True)
    run.add_argument("--task", default=RESIDUAL)
    run.add_argument("--mode", choices=MODES, default="interaction")
    run.add_argument("--feature-limit", type=float, default=3.0)
    run.add_argument("--rank-weight", type=float, default=0.1)
    run.add_argument("--auxiliary", choices=["chemical", "physical", "both"], default="both")
    run.add_argument("--matched-md", action="store_true")
    run.add_argument("--out", type=Path, required=True)
    score = subs.add_parser("predict")
    score.add_argument("--model", type=Path, required=True)
    score.add_argument("--input", type=Path, required=True)
    args = cli.parse_args()
    if args.action == "build":
        build(args.db, args.source, args.views, args.extra, args.review)
    elif args.action == "train":
        print(
            json.dumps(
                train(
                    args.db,
                    args.out,
                    args.task,
                    args.mode,
                    args.rank_weight,
                    args.matched_md,
                    args.auxiliary,
                    args.feature_limit,
                ),
                indent=2,
            )
        )
    else:
        model = json.loads(args.model.read_text())
        for line in args.input.read_text().splitlines():
            row = Features.model_validate_json(line)
            extrapolation = []
            for key, bounds in model["training_range"].items():
                value = getattr(row, key)
                if value is not None and (not bounds or not bounds[0] <= value <= bounds[1]):
                    extrapolation.append(key)
            result = predict(model, row)
            print(
                json.dumps(
                    dict(
                        task=model["task_id"],
                        unit=model["unit"],
                        extrapolation=extrapolation,
                        **result,
                    ),
                    allow_nan=False,
                )
            )


if __name__ == "__main__":
    main()
