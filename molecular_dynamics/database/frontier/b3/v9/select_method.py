"""Select using completed development runs. No access to exam arrays."""

from catalog import table, write, HERE
from pathlib import Path
import sys


def winner(file):
    items = table(file)
    winners = [r for r in items if r["qualified"] == "True"]
    if not winners:
        return "opening"
    return max(
        winners,
        key=lambda r: tuple(int(r[k]) for k in ["selected_match", "valid_match", "target_kept3"]),
    )["method"]


def select(data):
    controls = {x["method"]: int(x["alert"]) for x in data if x["kind"] == "control"}
    rows = {x["method"]: x for x in data if x["kind"] == "positive"}
    assert {r["panel"] for r in data} == {"dev"} and len(rows) == 6
    base = rows["compact"]
    for m, r in rows.items():
        assert int(r["runs"]) == 240
        eligible = (
            not controls[m]
            and int(r["selected_match"]) >= int(base["selected_match"])
            and all(int(r[k]) > int(base[k]) for k in ("valid_match", "target_kept3"))
        )
        yield dict(
            **{
                k: r[k]
                for k in "method valid_match selected_match geometric_frames geometric_tails kept3 target_kept3 open_target close_target confirmed".split()
            },
            alerts=controls[m],
            qualified=eligible,
        )


if __name__ == "__main__":
    path = Path(sys.argv[2])
    write(path, list(select(table(Path(sys.argv[1])))))
    print(winner(path))
