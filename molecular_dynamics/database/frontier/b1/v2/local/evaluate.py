"""Use preselected sites only. Run separately from the observation extractor."""

import sys
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent))
from panels import check, evaluate, read, run  # noqa:E402


def inputs():
    root = BASE / "inputs"
    train = read(root / "nominations.json")
    test = read(root / "held.json")
    check(
        test["nominations"]
        == run.digest(root / "nominations.json")
        == (root / "lock.txt").read_text().strip(),
        "lock",
    )
    check(train["screen"] == run.digest(root / "screen.csv"), "selection")
    for stem, meta in [("train", train), ("held", test)]:
        check(run.digest(root / (stem + ".npz")) == meta["sha256"], stem)
        check(
            meta["code"] == run.digest(BASE / "extract_sites.py")
            and meta["plan"] == run.digest(BASE / "plan.json"),
            stem,
        )
    with np.load(root / "train.npz") as a, np.load(root / "held.npz") as b:
        check(set(a.files) == set(b.files) == {row["name"] for row in train["sites"]}, "partition")
        for row in train["sites"]:
            key = row["name"]
            check(a[key].shape == (2, 400, 9) and b[key].shape == (3, 400, 9), key)
            x = np.concatenate([a[key], b[key]], axis=0)
            check(np.allclose((x[:, :, :2] ** 2).sum(axis=-1), 1), "unit circle")
            yield (
                key,
                dict(geometry=x[:, :, :2], contacts=x[:, :, 2:]),
                dict(
                    site=row,
                    feature_order=["chi1_sin", "chi1_cos"],
                    alternate="gamma_to_backbone_distances_nm",
                    nomination_lock=test["nominations"],
                ),
            )


if __name__ == "__main__":
    evaluate(inputs(), BASE, Path(sys.argv[1]), local=True)
