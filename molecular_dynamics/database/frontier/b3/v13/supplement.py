"""Pre-register the ordered source list before fetching coordinates."""

from pathlib import Path
from collections import defaultdict, Counter
import csv, hashlib, re, sys

HERE = Path(__file__).resolve().parent
B = HERE.parent


def table(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def write(p, rows):
    with p.open("x", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def menu(root):
    seen = set()
    for p in B.glob("v[1-4]/**/sources.csv"):
        for r in table(p):
            seen.add(r.get("pdb", "")[:4].upper())
    seen.update(r["pdb_chain"][:4] for r in table(B / "v2/overlap/chain_hashes.csv"))
    seen.update(r["domain"][:4].upper() for r in table(B.parent / "a4/v1/inputs/panel.csv"))
    cath = defaultdict(list)
    for l in (root / "cath.txt").read_text().splitlines():
        if not l.startswith("#") and l.strip():
            x = l.split()
            cath[x[0][:4].upper()].append(x)
    old = {tuple(x[1:5]) for k in seen for x in cath[k]}
    old.update(
        tuple(r["family"].split("."))
        for panel in ("v6/exam", "v7/reserve", "v8/exam", "v9/exam")
        for r in table(B / panel / "cases.csv")
    )
    seen.update(r["pdb"] for r in table(B / "v6/catalog.csv"))
    seen.update(r["pdb"] for r in table(B / "v8/catalog.csv"))
    seen.update(r["pdb"] for r in table(B / "v9/catalog.csv"))
    seen.update(r["pdb"] for v in (10, 11, 12, 13) for r in table(B / f"v{v}/catalog.csv"))
    seen.update(r["pdb"] for r in table(B / "v10/supplement.csv"))
    old.update(
        tuple(r["family"].split("."))
        for r in table(B / "v12/results/2027-01-01/analysis/exposed.csv")
    )
    families = Counter()
    out = []
    for l in (root / "entries.idx").read_text(errors="replace").splitlines()[2:]:
        r = l.strip().split("\t")
        if len(r) < 8:
            continue
        species = [
            x.strip().lower() for x in r[4].split(";") if x.strip().lower() != "synthetic construct"
        ]
        if not species or any(
            not re.fullmatch(
                r"homo sapiens|mus musculus|saccharomyces cerevisiae(?: s288c| \(strain atcc 204508 / s288c\))?",
                s,
            )
            for s in species
        ):
            continue
        k = r[0]
        if (
            k in seen
            or not cath.get(k)
            or re.search(
                "vaccine|immunodeficiency|parasite|coronavirus|toxin|virus|viral|hiv|pathogen|bacteri|antigen|antibody|infect|venom|prion|covid|sars|toxic|lethal|botulin|anthrax|influenz|ricin|pathogen|prion|neurotox|enterotox|virulence",
                l,
                re.I,
            )
        ):
            continue
        group = cath[k]
        if not all(
            x[0][5:] == "00" and 45 <= int(x[-2]) <= 105 and x[1:5] == group[0][1:5] for x in group
        ):
            continue
        if tuple(group[0][1:5]) in old:
            continue
        if r[7] == "SOLUTION NMR" and len(group) == 1:
            typ = "nmr"
        elif r[7] == "X-RAY DIFFRACTION" and len(group) >= 2:
            typ = "crystal"
        else:
            continue
        fam = ".".join(group[0][1:5])
        families[typ, fam] += 1
        out.append(
            dict(
                kind=typ,
                rank=families[typ, fam],
                pdb=k,
                family=fam,
                chains="".join(x[0][4] for x in group),
                species=r[4],
            )
        )
    return [
        x
        for t in ("nmr", "crystal")
        for x in sorted([v for v in out if v["kind"] == t], key=lambda y: (y["rank"], y["pdb"]))[
            :400
        ]
    ]


if __name__ == "__main__":
    root = Path(sys.argv[1])
    rows = menu(root)
    write(HERE / "supplement.csv", rows)
    print(Counter(r["kind"] for r in rows))
    for p in [root / "entries.idx", root / "cath.txt", HERE / "supplement.csv"]:
        print(p.name, digest(p))
