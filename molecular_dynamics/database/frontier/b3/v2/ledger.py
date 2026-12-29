"""Index all unique B3 primary runs without pooling heterogeneous evidence or scoring A1 by case."""

import csv
import sys
from pathlib import Path

V = Path(__file__).resolve().parent
B = V.parent
D = V / "results/2026-12-29"
A = V / "atomic/results/2026-12-29"
COLUMNS = (
    "panel level gate run case arm seed status kind matched control_alert "
    "censored first_steps first_cpu_s first_wall_s exposure_steps cpu_s wall_s evidence"
).split()


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def build():
    a1 = D / "a1"
    charges = {r["run"]: r for r in read(a1 / "costs.csv")}
    tasks = {r["slot"]: r for r in read(a1 / "tasks.csv") if r["task"] == "discovery"}
    official = read(V / "a1_review/results/2026-12-29/r01/per_seed.csv")
    assert len(official) == 30
    for r in official:
        assert r["hits"] == r["false_positives"] == r["submitted"] == "0"
        for case, info in tasks.items():
            job = f"{case}_{r['seed']}_{r['arm']}"
            cost = charges.get(job, {})
            assert bool(cost) == (info["status"] == "searched")
            yield dict(
                panel="A1",
                level="official",
                gate="base",
                run=job,
                case=case,
                arm=r["arm"],
                seed=r["seed"],
                status="abstain" if cost else "invalid_A",
                kind="withheld",
                exposure_steps=cost.get("steps", "0"),
                cpu_s=cost.get("cpu_s"),
                wall_s=cost.get("wall_s"),
                evidence=str((a1 / "tasks.csv").relative_to(B)),
            )
    for name in ["r01", "r02", "r03", "dev-local", "hold-base", "hold-local"]:
        old = name.startswith("r")
        d = (B / "v1/results/2026-12-29" if old else D) / name
        path = d / "scores/discoveries.csv"
        for r in read(path):
            flag = r["alert"] == "1"
            status = (
                "confirmed"
                if r["confirmed"] == "1"
                else ("censored" if r["kind"] == "positive" else ("alarm" if flag else "no_alarm"))
            )
            yield dict(
                panel=name,
                level="development" if name == "dev-local" else "geometry",
                gate="base" if old or name.endswith("base") else "local",
                status=status,
                matched=r["confirmed"],
                control_alert=r["alert"],
                evidence=str(path.relative_to(B)),
                **{
                    k: r[k]
                    for k in (
                        "run",
                        "case",
                        "arm",
                        "seed",
                        "kind",
                        "first_steps",
                        "first_cpu_s",
                        "first_wall_s",
                        "exposure_steps",
                        "cpu_s",
                        "wall_s",
                        "censored",
                    )
                },
            )
    path = A / "scores/discoveries.csv"
    for r in read(path):
        yield dict(
            panel="villin",
            level="chi1",
            gate="rotamer",
            kind="local_reference",
            case="HP35",
            run=r["trial"],
            matched=r["hits"],
            status="reference_match" if int(r["hits"]) else "censored",
            evidence=str(path.relative_to(B)),
            **{
                k: r[k]
                for k in (
                    "arm",
                    "seed",
                    "first_steps",
                    "first_cpu_s",
                    "first_wall_s",
                    "exposure_steps",
                    "cpu_s",
                    "wall_s",
                    "censored",
                )
            },
        )


def main(path):
    items = list(build())
    assert len(items) == 1490 == len({(r["panel"], r["run"]) for r in items})
    assert all((B / q["evidence"]).exists() for q in items)
    assert sum(int(q["exposure_steps"]) > 0 for q in items) == 1460
    if path.exists():
        assert read(path) == [{k: str(q.get(k) or "") for k in COLUMNS} for q in items]
        print("1490 primary records verified, including 30 input rejections")
    else:
        with path.open("x", newline="") as f:
            w = csv.DictWriter(f, fieldnames=COLUMNS, lineterminator="\n")
            w.writeheader()
            w.writerows(items)


if __name__ == "__main__":
    main(Path(sys.argv[1]) if sys.argv[1:] else D / "discoveries.csv")
