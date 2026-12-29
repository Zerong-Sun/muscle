"""Compare independent re-extractions and save their measured costs. No HDF5 files copied."""

import sys
from pathlib import Path

from panels import HERE, check, read, run


def compare(src, out):
    costs = []
    for group, folder in (("external", "external"), ("local", "local"), ("physical", "phys")):
        base = HERE / group / "inputs"
        new = src / folder
        for log in sorted(base.glob("*.json")):
            a, b = read(log), read(new / log.name)
            if group == "external":
                array = log.with_suffix(".npz").name
                fields = ["sha256", "plan", "extraction", "archive_sha256", "contacts", "geometry"]
            elif group == "local":
                array = "held.npz" if log.name == "held.json" else "train.npz"
                fields = ["plan", "code", "sha256"]
                if array == "train.npz":
                    fields += ["sites", "screen"]
                    check(
                        run.digest(new / "screen.csv")
                        == run.digest(base / "screen.csv")
                        == a["screen"],
                        "selection",
                    )
                else:
                    check(
                        run.digest(new / "nominations.json") == b["nominations"], "selection lock"
                    )
            else:
                array = "starts.npz"
                fields = ["plan", "cases", "atoms", "sha256", "source", "freeze"]
            check(all(a[k] == b[k] for k in fields), log)
            h = run.digest(base / array)
            check(h == run.digest(new / array), array)
            costs.append(
                dict(
                    group=group,
                    archive=array,
                    sha256=h,
                    identical=True,
                    wall_s=b["wall_s"],
                    cpu_s=b["cpu_s"],
                    gpu_hours=0,
                )
            )
    check(len(costs) == 7 and not out.exists(), "count or duplicate target")
    out.parent.mkdir(exist_ok=True, parents=True)
    run.write_csv(out, costs)
    print("7 archives identical", sum(r["cpu_s"] for r in costs), "CPU seconds")


if __name__ == "__main__":
    compare(Path(sys.argv[1]), Path(sys.argv[2]))
