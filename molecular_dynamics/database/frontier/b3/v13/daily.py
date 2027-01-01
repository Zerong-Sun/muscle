"""Check the frozen CATH 4.4 list and the public domain-boundary snapshot."""

from catalog import *
import gzip

root = Path(sys.argv[1])
seen = {r["pdb"] for v in [6, 8, 9, 10, 11, 12, 13] for r in table(B / f"v{v}/catalog.csv")}
seen.update(r["pdb"] for r in table(B / "v10/supplement.csv"))
blocked = {r["family"] for r in table(B / "v12/results/2027-01-01/analysis/exposed.csv")}
groups = defaultdict(list)
for line in gzip.open(root / "daily.gz", "rt"):
    item = line.split()
    groups[item[0][:4].upper()].append(item)
orig = defaultdict(set)
for line in (root / "cath.txt").read_text().splitlines():
    if line[:1] == "#" or not line.strip():
        continue
    item = line.split()
    orig[item[0][:4].upper()].add(".".join(item[1:5]))
out = []
skip = re.compile(
    "toxin|virus|viral|hiv|pathogen|bacteri|antigen|antibody|infect|venom|prion|covid|sars|toxic|lethal|botulin|anthrax|influenza|ricin|neurotox|enterotox|virulence",
    re.I,
)
for line in (root / "entries.idx").read_text(errors="replace").splitlines()[2:]:
    r = line.strip().split("\t")
    if (
        len(r) < 8
        or r[0] in seen
        or skip.search(line)
        or r[4].lower() not in ("homo sapiens", "mus musculus", "saccharomyces cerevisiae")
    ):
        continue
    k = r[0]
    group = groups.get(k)
    if not group:
        continue
    fam = group[0][2]
    if (
        not re.fullmatch(r"\d+\.\d+\.\d+\.\d+", fam)
        or fam in blocked
        or (orig[k] and orig[k] != {fam})
    ):
        continue

    def valid(x):
        m = re.fullmatch(r"(-?\d+)-(-?\d+):(.)", x[3]) if len(x) == 4 else None
        return (
            m
            and x[0][4] == m[3]
            and x[0][5:] == "00"
            and x[2] == fam
            and 45 <= int(m[2]) - int(m[1]) + 1 <= 105
        )

    if not all(valid(x) for x in group):
        continue
    if r[7] == "SOLUTION NMR" and len(group) == 1:
        kind = "nmr"
    elif r[7] == "X-RAY DIFFRACTION" and len(group) > 1:
        kind = "crystal"
    else:
        continue
    out.append(
        dict(
            kind=kind,
            rank=1,
            pdb=k,
            family=fam,
            chains="".join(x[0][4] for x in group),
            species=r[4],
        )
    )
out.sort(key=lambda x: x["pdb"])
print(Counter(r["kind"] for r in out))
for p in [root / "entries.idx", root / "cath.txt", root / "daily.gz"]:
    print(p.name, digest(p))

old = {r.get("pdb", "")[:4].upper() for p in B.glob("v[1-4]/**/sources.csv") for r in table(p)}
old.update(r["pdb_chain"][:4] for r in table(B / "v2/overlap/chain_hashes.csv"))
old.update(r["domain"][:4].upper() for r in table(B.parent / "a4/v1/inputs/panel.csv"))
prior = {fam for k in old for fam in orig[k]}
left = [r for r in out if r["family"] not in prior and r["pdb"] not in old]
print("after historical exclusion", [(r["pdb"], r["family"]) for r in left])
for r in left:
    print(
        r["pdb"],
        [
            line.split()[-2]
            for line in (root / "cath.txt").read_text().splitlines()
            if line[:4].upper() == r["pdb"]
        ],
    )
