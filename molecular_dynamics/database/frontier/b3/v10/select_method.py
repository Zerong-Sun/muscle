"""Apply preregistered development ordering, never reading q or blind outcomes."""

from catalog import table, write
from pathlib import Path
import sys


def select(folder):
    cases = table(folder / "cases.csv")
    joints = table(folder / "same_segment.csv")
    assert all(x["panel"] == "dev" and x["case"] != "n05" for x in cases + joints)
    for name in sorted(set(x["method"] for x in cases)):
        subset = [r for r in cases if r["method"] == name]
        rows = [r for r in subset if r["kind"] == "positive"]
        same = [r for r in joints if r["method"] == name]
        assert len(rows) == len(same) == 7 and len(subset) == 14
        yield dict(
            method=name,
            joint_cases=sum(int(r["joint"]) > 0 for r in same),
            joint=sum(int(r["joint"]) for r in same),
            frame_cases=sum(int(r["geometric_frames"]) > 0 for r in rows),
            frames=sum(int(r["geometric_frames"]) for r in rows),
            kept=sum(int(r["target_kept3"]) for r in same),
            joint_tail=sum(int(r["joint_tail"]) for r in same),
            alerts=sum(int(r["alert"]) for r in subset),
        )


def winner(path):
    options = [
        r for r in table(path) if r["method"] not in ["compact", "diffuse"] and not int(r["alerts"])
    ]
    return max(
        sorted(options, key=lambda r: r["method"]),
        key=lambda r: tuple(
            int(r[k]) for k in ("joint_cases", "joint", "frame_cases", "frames", "kept")
        ),
    )["method"]


if __name__ == "__main__":
    path = Path(sys.argv[2])
    write(path, list(select(Path(sys.argv[1]))))
    print(winner(path))
