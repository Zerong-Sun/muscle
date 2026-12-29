"""Create a new immutable archive index. Do not regenerate on top of a published seal."""

from pathlib import Path

from common import HERE, digest
from transfer_b2 import A2


def seal():
    files = [
        p
        for p in Path(".").rglob("*")
        if p.is_file() and not any(c.startswith(".") or c == "__pycache__" for c in p.parts)
    ]
    other = Path("../../internal")
    files.extend((other / "data").glob("*.*"))
    files.extend(
        other / name
        for name in (
            "system_md.py",
            "crossing.py",
            "torsions.py",
            "moment.py",
            "elastic.py",
            "baseline.py",
            "closure.py",
            "assess.py",
            "results/conformations.npz",
            "results/pools.npz",
            "results/costs.csv",
            "results/controls.csv",
            "results/transfer.csv",
            "results/allocation.csv",
        )
    )
    files.extend(
        Path(x)
        for x in (
            "../../sampling/source.csv",
            "../../selection_replay/coverage.csv",
            "../../generation/produce.py",
            "../../generation/propose.py",
            "../../../../gpu/src/run.py",
            "../../../../requirements.txt",
        )
    )
    files.append(Path("../..") / A2.relative_to(HERE.parents[1]))
    assert Path.cwd() == HERE
    lines = [f"{digest(p)}  {p}\n" for p in sorted(set(files)) if p.name != ".DS_Store"]
    with Path("SHA256SUMS").open("x") as stream:
        stream.writelines(lines)


if __name__ == "__main__":
    seal()
