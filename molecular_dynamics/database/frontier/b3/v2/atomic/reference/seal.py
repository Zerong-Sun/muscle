"""Create the numerical reference summary, then seal the archive. No access to search outputs."""

from datetime import datetime

from adjudicate import DATA, HERE, digest
from verify import SEALED, check_labels, hashes, read

ARCHIVE = SEALED / DATA


def report():
    hashes(HERE / "preregistered.sha256")
    hashes(HERE / "amended.sha256")
    n = check_labels(SEALED)
    targets = read(SEALED / "targets.csv")
    sites = read(SEALED / "sites.csv")
    entries = read(SEALED / "candidates.csv")
    costs = read(ARCHIVE / "costs.csv")
    assert len(entries) == 2 * len(sites)
    assert len(targets) == n
    assert len(costs) == 4
    start = min(datetime.fromisoformat(r["start"]) for r in costs)
    finish = max(datetime.fromisoformat(r["finish"]) for r in costs)
    cpu = sum(float(r["cpu_s"]) for r in costs)
    wall = sum(float(r["wall_s"]) for r in costs)
    m = len(entries)
    rows = []
    for label, col in [
        ("5 ps，外限 45°，主判据", "references"),
        ("2 ps，外限 45°", "refs_2ps"),
        ("10 ps，外限 45°", "refs_10ps"),
        ("5 ps，外限 40°", "refs_40deg"),
        ("逐条打乱后，5 ps，外限 45°", "refs_shuffled"),
    ]:
        count = sum(int(r[col]) >= 2 for r in entries)
        kept = sum(int(r[col]) >= 2 and r["status"] == "target" for r in entries)
        rows.append(f"| {label} | {count} | {kept} | {count - kept} |")
    text = (
        (HERE / "report.txt")
        .read_text()
        .format(
            n=n,
            sites=len(sites),
            m=m,
            unknown=m - n,
            rows="\n".join(rows),
            start=start,
            finish=finish,
            seconds=(finish - start).total_seconds(),
            wall=wall,
            cpu=cpu,
        )
    )
    with (SEALED / "README.md").open("x") as f:
        f.write(text)


def seal():
    report()
    entries = sorted(
        p
        for p in HERE.rglob("*")
        if p.is_file()
        and p.name != ".DS_Store"
        and not set(p.relative_to(HERE).parts) & {"checkpoints", "__pycache__"}
        and p != HERE / "seal.sha256"
    )
    with (HERE / "seal.sha256").open("x") as f:
        for p in entries:
            f.write(f"{digest(p)}  {p.relative_to(HERE)}\n")
    print("seal.sha256", digest(HERE / "seal.sha256"))


if __name__ == "__main__":
    seal()
