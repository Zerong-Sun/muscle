"""A4 reviewer-side exposure audit. Release only whole-panel counts, never case rows."""

import argparse
import base64
import csv
import gzip
import json
import tarfile
from collections import defaultdict
from dataclasses import dataclass
from datetime import date
from itertools import combinations, product
from pathlib import Path

import numpy as np

from ....a1.v1 import benchmark as a1
from ....a1.v1.panel import AA
from ....a2.v1 import sources

HERE = Path(__file__).resolve().parent
STARTS = HERE.parent / "inputs"
RUN = a1.HERE / "results/2026-12-29/run-01"
B3 = a1.FRONTIER / "b3/v1"
EXCLUSIONS = a1.HERE / "exclusions.csv"
REPORT = HERE / "results/2026-12-29/run-01/audit.json"
CUTOFF = date(2002, 12, 31)
THRESHOLDS = (0.45, 0.50, 0.55)


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def inputs():
    files = [
        Path(__file__),
        HERE / "parents.csv",
        HERE / "parents.py",
        STARTS / "panel.csv",
        STARTS / "accessions.csv",
        STARTS / "starts.npz",
        RUN / "answers.fernet",
        RUN / "public/split.json",
        a1.PATH_DATA,
        sources.VILLIN,
        Path(sources.__file__),
        Path(sources.__file__).with_name("classification.csv"),
        *(a1.HERE / s for s in a1.SCRIPTS),
    ]
    return {str(p.relative_to(a1.FRONTIER)): a1.checksum(p.read_bytes()) for p in files}


@dataclass(eq=False, repr=False)
class Chain:
    pdb: str
    uniprot: frozenset
    full: str
    observed: str
    xyz: np.ndarray

    def __post_init__(self):
        if (
            not self.full
            or set(self.full) - set(AA.values())
            or not set(self.observed) <= set(self.full)
            or len(self.observed) < 6
            or self.xyz.shape != (len(self.observed), 3)
            or not np.isfinite(self.xyz).all()
        ):
            raise ValueError("invalid polymer or coordinate table")


def reference_domains():
    public = rows(STARTS / "panel.csv")
    metadata = rows(HERE / "parents.csv")
    parents = {r["domain"]: r for r in metadata}
    independent = rows(STARTS / "accessions.csv")
    if len(independent) != 9 or {r["domain"] for r in public} != {r["domain"] for r in independent}:
        raise ValueError("incomplete accession map")
    for r in independent:
        observed = parents[r["domain"]]
        if (
            r["uniprot"] != observed["uniprot"]
            or r["sha256"] != observed["response_sha256"]
            or r["chain"] != observed["chain"]
        ):
            raise ValueError("inconsistent accession map")
    identity = sources._identity("villin")
    public.append(
        dict(
            domain="villin",
            parent="1yrf",
            sequence=identity["sequence"],
            sequence_sha256=identity["sequence_hash"],
        )
    )
    if len(parents) != 10 or len(public) != 10 or {r["domain"] for r in public} != set(parents):
        raise ValueError("missing public comparator")
    chains = []
    with np.load(STARTS / "starts.npz") as x, np.load(a1.PATH_DATA) as z:
        for r in public:
            ref = parents[r["domain"]]
            seq = r["sequence"]
            if (
                r["parent"].upper() != ref["pdb"]
                or ref["chain"] != "A"
                or a1.checksum(seq.encode()) != r["sequence_sha256"]
            ):
                raise ValueError("mismatched parent or sequence")
            xyz = z["villin_initial"] if r["domain"] == "villin" else x[r["domain"]]
            uniprot = frozenset(filter(None, ref["uniprot"].split("|")))
            chains.append(Chain(ref["pdb"], uniprot, seq, seq, xyz.astype(float) * 10))
    return chains


def pdb_chains(pdb, data):
    """One representative per observed residue and model, in source Å."""
    full = defaultdict(list)
    ids = defaultdict(set)
    models = defaultdict(dict)
    model = 1
    for s in data.decode("ascii").splitlines():
        if s.startswith("MODEL "):
            model = int(s.split()[1])
        elif s.startswith("SEQRES"):
            full[s[11]].extend(AA[res] for res in s[19:].split())
        elif s.startswith("DBREF ") and s[26:32].strip() == "UNP":
            ids[s[12]].add(s[33:41].strip())
        elif s.startswith("ATOM  ") and s[12:16] == " CA " and s[16] in (" ", "A"):
            atoms = models[model, s[21]]
            key = s[22:27]
            if key in atoms:
                raise ValueError("repeated atom")
            atoms[key] = (AA[s[17:20]], [float(s[i : i + 8]) for i in (30, 38, 46)])
    if not models or {chain for _, chain in models} != set(full):
        raise ValueError("incomplete chain table")
    for (_, chain), atoms in models.items():
        seq, xyz = zip(*atoms.values(), strict=True)
        yield Chain(pdb, frozenset(ids[chain]), "".join(full[chain]), "".join(seq), np.array(xyz))


def earlier_panels(folder):
    """Validate original PDB bytes against frozen A1 exclusions. Never unpack onto disk."""
    known = rows(EXCLUSIONS)
    if len(known) != 19 or len({r["pdb"] for r in known}) != 19:
        raise ValueError("incomplete prior panel registry")
    chains = []
    for name in sorted({r["prior_panel"] for r in known}):
        expected = [r for r in known if r["prior_panel"] == name]
        panel = folder / name
        if {a1.checksum((panel / "sources.csv").read_bytes())} != {
            r["manifest_sha256"] for r in expected
        }:
            raise ValueError("different B3 panel")
        with tarfile.open(panel / "sealed/sources.tar.gz", mode="r:gz") as archive:
            for r in expected:
                data = archive.extractfile(r["pdb"] + ".pdb").read()
                if a1.checksum(data) != r["structure_sha256"]:
                    raise ValueError("different B3 source")
                chains.extend(pdb_chains(r["pdb"], data))
    return chains


def date_bound(revision):
    # A revision at/before the cutoff implies availability. A later revision says nothing.
    day, month, year = revision.upper().split("-")
    year = int(year)
    months = "JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC".split()
    dt = date(1900 + year if year >= 71 else 2000 + year, months.index(month) + 1, int(day))
    if dt > date(2026, 12, 29):
        raise ValueError("unexpected revision date")
    return dt <= CUTOFF


def blind(key):
    split, payload = a1.unlock(RUN, key)
    evidence = payload["evidence"]
    manifest = json.loads(base64.b64decode(evidence["manifest.json"]))
    packed = base64.b64decode(evidence["ca.json.gz"])
    if a1.checksum(packed) != manifest["archive_sha256"]:
        raise ValueError("different evidence")
    cache = json.loads(gzip.decompress(packed))
    cases = []
    public = {r["sequence"] for r in split["cases"] if r["task"] == "discovery"}
    src = manifest["sources"]
    dates = {k: date_bound(v["revision"]) for k, v in src.items()}
    for row in manifest["cases"]:
        pair = []
        for side in ("a", "b"):
            sel = row[side]
            source = src[sel["pdb"]]
            datum = cache[row["id"]][side]
            seq = datum["sequence"]
            if a1.checksum(seq.encode()) != sel["sequence_sha256"]:
                raise ValueError("different sequence")
            ca = np.array(datum["ca_1e_4_nm"])
            obs = "".join(seq[i - 1] for i in ca[:, 0])
            pair.append(
                Chain(
                    sel["pdb"].upper(),
                    frozenset(source["uniprot_accessions"]),
                    seq,
                    obs,
                    ca[:, 1:] / 1000,
                )
            )
        if pair[0].full != pair[1].full:
            raise ValueError("different paired sequences")
        cases.append(pair)
    if (
        len(cases) != len(public)
        or {pair[0].full for pair in cases} != public
        or len(cases) != 12
        or len(src) != 20
    ):
        raise ValueError("inconsistent panel")
    return cases, {
        "revision_at_or_before_cutoff": sum(dates.values()),
        "release_unresolved_at_cutoff": len(dates) - sum(dates.values()),
        "verified_post_cutoff": 0,
        "without_uniprot": sum(not r["uniprot_accessions"] for r in src.values()),
    }


def ungapped(x, y):
    """Test all relative offsets, including a domain embedded in a longer sequence."""
    a = np.frombuffer(x.encode(), dtype=np.uint8)
    b = np.frombuffer(y.encode(), dtype=np.uint8)
    n, m = len(a), len(b)
    minimum = (4 * min(n, m) + 4) // 5
    for offset in range(minimum - m, n - minimum + 1):
        i, j = max(offset, 0), max(-offset, 0)
        size = min(n - i, m - j)
        if 10 * np.count_nonzero(a[i : i + size] == b[j : j + size]) >= 3 * size:
            return True
    return False


def local_aligner():
    from Bio.Align import PairwiseAligner, substitution_matrices

    return PairwiseAligner(
        mode="local",
        substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10,
        extend_gap_score=-1,
    )


def gapped(x, y, aligner):
    match = next(iter(aligner.align(x, y)), None)
    if match is None:
        return False
    i, j = match.indices
    aligned = (i >= 0) & (j >= 0)
    size = int(aligned.sum())
    identities = sum(x[u] == y[v] for u, v in zip(i[aligned], j[aligned], strict=True))
    return 5 * size >= 4 * min(len(x), len(y)) and 10 * identities >= 3 * size


def signals(x, y, aligner, cache):
    """All event types are allowed to overlap. Never expose a per-pair result."""
    pair = x.full, y.full
    if pair not in cache:
        cache[pair] = (ungapped(*pair), gapped(*pair, aligner))
    direct, local = cache[pair]
    return {
        "parent": x.pdb == y.pdb,
        "accession": bool(x.uniprot & y.uniprot),
        "exact": x.full == y.full,
        "containment": x.full != y.full and (x.full in y.full or y.full in x.full),
        "ungapped": direct,
        "gapped": local,
    }


def structure(x, y):
    import tmtools

    tm = tmtools.tm_align(x.xyz, y.xyz, x.observed, y.observed)
    scores = tm.tm_norm_chain1, tm.tm_norm_chain2
    if not all(0 <= score <= 1 for score in scores):
        raise ValueError("invalid structural alignment")
    return max(scores)


def propagate(n, links, direct):
    groups = list(range(n))
    for i, j in links:
        a, b = groups[i], groups[j]
        groups = [a if c == b else c for c in groups]
    hit = {groups[i] for i in direct}
    return len(set(groups)), sum(g in hit for g in groups)


def compare(cases, pool):
    aligner = local_aligner()
    cache = {}
    comparisons = 0
    direct = [defaultdict(set) for _ in THRESHOLDS]
    within = [set() for _ in THRESHOLDS]

    def inspect(i, j, a, b):
        nonlocal comparisons
        comparisons += 1
        shared = signals(a, b, aligner, cache)
        tm = structure(a, b)
        for index, threshold in enumerate(THRESHOLDS):
            if tm < threshold and not any(shared.values()):
                continue
            if j is not None:
                within[index].add((i, j))
            else:
                for event, found in {**shared, "tm": tm >= threshold, "any": True}.items():
                    if found:
                        direct[index][event].add(i)

    for i, pair in enumerate(cases):
        for a, b in product(pair, pool):
            inspect(i, None, a, b)
    for (i, pair), (j, other) in combinations(enumerate(cases), 2):
        for a, b in product(pair, other):
            inspect(i, j, a, b)
    sweep = []
    for index, threshold in enumerate(THRESHOLDS):
        matches = direct[index]
        components, blocked = propagate(len(cases), within[index], matches["any"])
        sweep.append(
            dict(
                threshold=threshold,
                direct={
                    key: len(matches[key])
                    for key in (
                        "parent",
                        "accession",
                        "exact",
                        "containment",
                        "ungapped",
                        "gapped",
                        "tm",
                        "any",
                    )
                },
                within_edges=len(within[index]),
                blind_components=components,
                flagged_including_transitive=blocked,
            )
        )
    return comparisons, sweep


def audit(key, folder):
    import Bio
    import tmtools

    cases, metadata = blind(key)
    domains = reference_domains()
    earlier = earlier_panels(folder)
    if len(earlier) != 70 or len({x.pdb for x in earlier}) != 19:
        raise ValueError("incomplete B3 extraction")
    comparisons, sweep = compare(cases, domains + earlier)
    result = dict(
        schema="A4.sealed.v1",
        input_sha256=inputs(),
        packages=dict(numpy=np.__version__, tmtools=tmtools.__version__, biopython=Bio.__version__),
        blind_cases=len(cases),
        excluded_visible_paths=6,
        comparator_domains=len(domains),
        b3_entries=len({x.pdb for x in earlier}),
        b3_model_chains=len(earlier),
        comparator_missing_accessions=sum(not x.uniprot for x in domains + earlier),
        blind_sources=metadata,
        screening_cutoff=CUTOFF.isoformat(),
        comparisons=comparisons,
        primary_tm=0.50,
        screening=sweep,
        pretraining_unknown=len(cases),
        zero_shot_eligible=0,
    )
    validate(result)
    return result


def validate(report):
    """Public consistency check. This cannot substitute for a key-bearing replay."""
    if report["input_sha256"] != inputs():
        raise ValueError("different input or evaluator")
    n = report["blind_cases"]
    if not (
        n == 12
        and report["schema"] == "A4.sealed.v1"
        and report["pretraining_unknown"] == n
        and report["zero_shot_eligible"] == 0
        and report["excluded_visible_paths"] == 6
        and report["b3_entries"] == 19
        and report["comparator_domains"] == 10
        and report["b3_model_chains"] == 70
        and report["comparator_missing_accessions"] == 0
        and report["comparisons"] == 2 * n * 80 + 2 * n * (n - 1)
        and report["screening_cutoff"] == CUTOFF.isoformat()
        and report["primary_tm"] == 0.50
    ):
        raise ValueError("different scope or unsupported novelty claim")
    src = report["blind_sources"]
    if (
        not 0 <= src["without_uniprot"] <= 20
        or not 0 <= src["revision_at_or_before_cutoff"] <= 20
        or src["revision_at_or_before_cutoff"] + src["release_unresolved_at_cutoff"] != 20
        or src["verified_post_cutoff"] != 0
    ):
        raise ValueError("invalid date claim")
    upper = n
    previous_tm = n
    for t, row in zip(THRESHOLDS, report["screening"], strict=True):
        d = row["direct"]
        blocked = row["flagged_including_transitive"]
        if not (
            row["threshold"] == t
            and set(d)
            == {"parent", "accession", "exact", "containment", "ungapped", "gapped", "tm", "any"}
            and all(0 <= m <= d["any"] for m in d.values())
            and d["tm"] <= previous_tm
            and d["any"] <= sum(d.values()) - d["any"]
            and d["any"] <= blocked <= upper
            and 1 <= row["blind_components"] <= n
            and 0 <= row["within_edges"] <= n * (n - 1) // 2
        ):
            raise ValueError("invalid aggregate counts")
        upper = blocked
        previous_tm = d["tm"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--key", type=Path)
    parser.add_argument("--b3", type=Path, default=B3)
    parser.add_argument("--create", type=Path)
    args = parser.parse_args()
    if args.create:
        if not args.key:
            parser.error("reviewer key required")
        report = audit(args.key, args.b3)
        a1.save(args.create, json.dumps(report, indent=2, sort_keys=True).encode() + b"\n")
    else:
        report = json.loads(REPORT.read_bytes())
        validate(report)
        if args.key and audit(args.key, args.b3) != report:
            raise ValueError("reviewer replay differs from published counts")
    print(
        json.dumps(
            {
                "verified_inputs": True,
                "reviewer_replay": bool(args.key),
                "summary": report["screening"][1],
            }
        )
    )


if __name__ == "__main__":
    main()
