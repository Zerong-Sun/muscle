"""Reconcile release dates offline using complete catalogs, without targeted database queries."""

import argparse
import json
from datetime import date
from pathlib import Path

from . import run

REPORT = run.REPORT.with_name("cutoff.json")


def label(pair, early, current):
    if not pair <= current:
        return "unknown"
    n = len(pair & early)
    return "pre" if n == len(pair) else "post" if n == 0 else "mixed"


def inputs():
    return {
        p.name: run.a1.checksum(p.read_bytes())
        for p in (
            Path(__file__),
            run.HERE / "archive.py",
            run.HERE / "run.py",
            run.STARTS / "panel.csv",
            run.RUN / "answers.fernet",
        )
    }


def lookup(folder, key):
    catalogs = {}
    metadata = {}
    for name in ("early", "current"):
        data = (folder / (name + ".txt")).read_bytes()
        ids = data.decode("ascii").splitlines()
        catalogs[name] = set(ids)
        if ids != sorted(catalogs[name]):
            raise ValueError("duplicate or unsorted catalog")
        metadata[name] = dict(n=len(ids), sha256=run.a1.checksum(data))
    early, current = catalogs["early"], catalogs["current"]
    if not early or not early < current:
        raise ValueError("inconsistent catalog")
    public = run.rows(run.STARTS / "panel.csv")
    for row in public:
        parent = row["parent"].upper()
        if parent not in current or (parent in early) != (
            date.fromisoformat(row["first_release"]) <= run.CUTOFF
        ):
            raise ValueError("independent date check failed")
    cases, _ = run.blind(key)
    groups = [{x.pdb for x in pair} for pair in cases]
    all_pdb = set.union(*groups)
    labels = [label(pair, early, current) for pair in groups]
    return dict(
        schema="A4.cutoff.v1",
        cutoff=run.CUTOFF.isoformat(),
        input_sha256=inputs(),
        catalog=metadata,
        comparator_dates_checked=len(public),
        sources=dict(
            pre=len(all_pdb & early),
            post=len(all_pdb & (current - early)),
            unknown=len(all_pdb - current),
        ),
        cases={k: labels.count(k) for k in ("pre", "post", "mixed", "unknown")},
        eligible_for_unseen_claim=0,
    )


def validate(d):
    if (
        d["schema"] != "A4.cutoff.v1"
        or d["cutoff"] != run.CUTOFF.isoformat()
        or d["input_sha256"] != inputs()
        or d["comparator_dates_checked"] != 9
        or d["eligible_for_unseen_claim"] != 0
        or set(d["sources"]) != {"pre", "post", "unknown"}
        or set(d["cases"]) != {"pre", "post", "mixed", "unknown"}
        or sum(d["cases"].values()) != 12
        or sum(d["sources"].values()) != 20
        or min(*d["cases"].values(), *d["sources"].values()) < 0
        or not 0 < d["catalog"]["early"]["n"] < d["catalog"]["current"]["n"]
    ):
        raise ValueError("inconsistent aggregate or unsupported exposure claim")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--key", type=Path)
    parser.add_argument("--catalog", type=Path)
    parser.add_argument("--create", type=Path)
    args = parser.parse_args()
    if bool(args.key) != bool(args.catalog):
        parser.error("provide both key and catalog")
    if args.create:
        if not args.key:
            parser.error("reviewer key required")
        d = lookup(args.catalog, args.key)
        validate(d)
        run.a1.save(args.create, json.dumps(d, sort_keys=True, indent=2).encode() + b"\n")
    else:
        d = json.loads(REPORT.read_bytes())
        validate(d)
        if args.key and d != lookup(args.catalog, args.key):
            raise ValueError("different catalogs or date counts")
    print(json.dumps(dict(reviewer_replay=bool(args.key), sources=d["sources"], cases=d["cases"])))


if __name__ == "__main__":
    main()
