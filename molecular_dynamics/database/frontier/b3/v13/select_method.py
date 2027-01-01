"""Apply preregistered development ordering, never reading holdout or blind outcomes."""

from catalog import table, write
from pathlib import Path
import sys


def select(folder):
    cases = table(folder / "cases.csv")
    picked = table(folder / "coverage.csv")
    hits = [x for x in table(folder / "raw.csv") if x["panel"] == "dev"]
    joints = table(folder / "same_segment.csv")
    assert all(x["panel"] == "dev" and x["case"] not in ("n05", "p07") for x in cases + joints)
    for name in sorted(set(x["method"] for x in cases)):
        subset = [r for r in cases if r["method"] == name]
        rows = [r for r in subset if r["kind"] == "positive"]
        same = [r for r in joints if r["method"] == name]
        assert len(rows) == len(same) == 9 and len(subset) == 16
        data = [
            r
            for r in table(folder / "departure.csv")
            if r["method"] == name and r["panel"] == "dev"
        ]
        assert len(data) == 9
        yield dict(
            far=sum(int(r["valid_far"]) for r in data),
            retained=sum(int(r["first_and_last3"]) for r in data),
            first=sum(int(r["first3"]) for r in data),
            method=name,
            joint_cases=sum(int(r["joint"]) > 0 for r in same),
            joint=sum(int(r["joint"]) for r in same),
            picked_cases=sum(
                x["method"] == name and x["scope"] == "selected" and int(x["match"]) > 0
                for x in picked
            ),
            joint_picks=sum(
                x["method"] == name and int(x["selected"]) and int(x["target"]) >= 3 for x in hits
            ),
            frame_cases=sum(int(r["geometric_frames"]) > 0 for r in rows),
            frames=sum(int(r["geometric_frames"]) for r in rows),
            kept=sum(int(r["target_kept3"]) for r in same),
            joint_tail=sum(int(r["joint_tail"]) for r in same),
            alerts=sum(int(r["alert"]) for r in subset),
        )


def winner(path):
    options = [
        r
        for r in table(path)
        if r["method"] not in ["compact", "clasp", "focus"]
        and not int(r["alerts"])
        and int(r["far"]) >= 1728
    ]
    if not options:
        return "compact"
    return max(
        sorted(options, key=lambda r: r["method"]),
        key=lambda r: tuple(
            int(r[k])
            for k in ("joint_cases", "joint", "frame_cases", "joint_picks", "retained", "first")
        ),
    )["method"]


if __name__ == "__main__":
    path = Path(sys.argv[2])
    write(path, list(select(Path(sys.argv[1]))))
    print(winner(path))
