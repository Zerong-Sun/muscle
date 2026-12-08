"""Prepare local profile-seed A3M inputs for published industrial GH10 XynR chains."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from build_report_views import digest
from mac_training_af2_public_msa import ALPHABET, identity_neff, project_query
from mac_training_baselines import read_table
from pyhmmer import easel, hmmer, plan7
from verify_dataset import require

PUBLISHED_TARGETS = {
    "XynR_T315S": (
        "ct-4ade81827a14d256b071ef47",
        "38642109ef169713a543c56b61a7feeb582fcf896e6abb5e3de2a0acd6d053cd",
    ),
    "XynR_WT": (
        "ct-8c7a4d02b9fdf393b81c4d03",
        "8963ef2c71311a0a4448fb44d485c9ea07c4e7f4586bcd62265d4a7e1c4f51f7",
    ),
    "XynR_T315N": (
        "ct-74e18f1e138e09c0114e6904",
        "96d9de894890f43039751d1642ead09556c86447193f1a3b02f05ace1868bd67",
    ),
    "XynR_T315H": (
        "ct-ed0080d974caf6ff4681e2f0",
        "c831c9429aaf845c050746c5c275dd928d8a6db9a7355c904175b24d3e983b7d",
    ),
}
REFERENCE_TARGETS = ("XynR_T315S", "XynR_WT")
ADDITIONAL_TARGETS = ("XynR_T315N", "XynR_T315H")
SOURCE = "https://www.ebi.ac.uk/interpro/api/entry/pfam/PF00331/?annotation=alignment:seed"
PAPER = "https://www.nature.com/articles/s41598-024-57819-z"
PFAM = "PF00331.28"
SEED_REFERENCES = frozenset(
    (
        "XYNA_CELJU",
        "B3PDA8_CELJU",
        "F4H454_CELFA",
        "Q8CJQ1_STRCO",
        "K5X6J7_AGABU",
        "XYNF1_ASPOR",
        "XYN3_TRIR6",
        "XYN2_PYRO7",
        "Q9WXS5_THEMA",
        "XYNZ_ACET2",
        "B3PC74_CELJU",
        "B8I5C0_RUMCH",
        "XYNA_THEMA",
        "A3DGI0_ACET2",
        "A3DDW7_ACET2",
    )
)


def load_public_seed(seed_path, hmm_path):
    seed_manifest = json.loads((seed_path.parent / "manifest.json").read_text(encoding="utf-8"))
    source = next(item for item in seed_manifest if item["pfam_version"] == PFAM)
    require(
        source["sha256"] == digest(seed_path) and source["source"] == SOURCE,
        "Downloaded public seed differs from its pinned file",
    )
    with easel.MSAFile(seed_path, format="stockholm") as handle:
        seed = handle.read()
    with plan7.HMMFile(hmm_path) as handle:
        model = handle.read()
    require(seed.accession == model.accession == PFAM, "GH10 seed and profile version differ")
    require(
        len(seed.sequences) == model.nseq == source["seed_rows"], "Seed membership count changed"
    )
    reviewed = {
        name: "".join(c for c in row.upper() if c in ALPHABET)
        for name, row in zip(seed.names, seed.alignment, strict=True)
        if name.split("/", 1)[0] in SEED_REFERENCES
    }
    require(len(reviewed) == len(SEED_REFERENCES), "Reviewed public membership changed")
    return seed, model, reviewed


def target_chains(views, names=REFERENCE_TARGETS):
    manifest = json.loads((views / "views_manifest.json").read_text(encoding="utf-8"))
    constructs = {row["construct_id"]: row for row in read_table(views, "constructs.csv", manifest)}
    targets = {}
    for name in names:
        cid, expected_sha = PUBLISHED_TARGETS[name]
        chains = json.loads(constructs[cid]["chains_json"])
        require(
            len(chains) == 1 and chains[0]["sequence_sha256"] == expected_sha,
            f"{name}: published assay chain differs",
        )
        sequence = chains[0]["sequence"]
        require(
            len(sequence) == 360
            and set(sequence) <= ALPHABET
            and sha256(sequence.encode()).hexdigest() == expected_sha,
            f"{name}: sequence identity changed",
        )
        targets[name] = sequence
    wt = targets["XynR_WT"]
    for name, sequence in targets.items():
        if name == "XynR_WT":
            continue
        differences = [
            (i, a, b) for i, (a, b) in enumerate(zip(wt, sequence, strict=True)) if a != b
        ]
        require(
            differences == [(315, "T", name[-1])], f"{name}: published residue crosswalk differs"
        )
    return targets, manifest


def project(model, targets, reviewed):
    sequences = [
        easel.TextSequence(name=name.encode(), sequence=sequence).digitize(model.alphabet)
        for name, sequence in {**targets, **reviewed}.items()
    ]
    aligned = hmmer.hmmalign(model, sequences, cpus=1, trim=False, all_consensus_cols=True)
    ref = aligned.reference
    require(ref.count("x") == model.M, "Pfam profile match positions differ")
    rows = dict(zip(aligned.names, aligned.alignment, strict=True))
    seed_states = {
        name: [symbol for symbol, state in zip(rows[name], ref, strict=True) if state == "x"]
        for name in reviewed
    }
    mappings = {name: project_query(query, ref, rows[name]) for name, query in targets.items()}
    require(
        len({tuple(mapping) for mapping in mappings.values()}) == 1,
        "Target and comparison must use the same match-state coordinates",
    )
    result = {}
    n_positions = sum(position is not None for position in next(iter(mappings.values())))
    for name, query in targets.items():
        output = [(name, query)]
        seen = {query}
        for other, states in seed_states.items():
            sequence = ["-"] * len(query)
            for position, state in zip(mappings[name], states, strict=True):
                if position is not None and state.upper() in ALPHABET:
                    sequence[position] = state.upper()
            projection = "".join(sequence)
            if projection not in seen and projection.count("-") <= len(query) - 0.75 * n_positions:
                seen.add(projection)
                output.append((other, projection))
        require(len(output) > 3, f"{name}: too few distinct supported seed rows")
        result[name] = output, n_positions
    return result


def run(views, seed_path, hmm_path, output, formal_additional=False):
    names = REFERENCE_TARGETS + ADDITIONAL_TARGETS if formal_additional else REFERENCE_TARGETS
    targets, view_manifest = target_chains(views, names)
    seed, model, reviewed = load_public_seed(seed_path, hmm_path)
    inputs = project(model, targets, reviewed)
    manifests = {}
    for name, (rows, mapped) in inputs.items():
        if formal_additional and name not in ADDITIONAL_TARGETS:
            continue
        target_dir = output / "wt-control" if name == "XynR_WT" else output
        target_dir.mkdir(parents=True, exist_ok=True)
        query = targets[name]
        path = target_dir / f"{name}.a3m"
        require(
            rows[0] == (name, query) and all(len(row) == len(query) for _, row in rows),
            "Projection failed to preserve the full assay chain axis",
        )
        path.write_text("".join(f">{key}\n{row}\n" for key, row in rows), encoding="ascii")
        support = [sum(row[i] != "-" for _, row in rows[1:]) for i in range(len(query))]
        cid, sequence_hash = PUBLISHED_TARGETS[name]
        task = {
            "construct_id": cid,
            "sequence_sha256": sequence_hash,
            "a3m": path.name,
            "a3m_sha256": digest(path),
            "rows": len(rows),
            "query_residues": len(query),
            "mapped_profile_residues": mapped,
            "homolog_covered_residues": sum(value > 0 for value in support),
            "homolog_support_per_query_residue": support,
            "neff_identity_80pct": identity_neff([row for _, row in rows], 0.7 * mapped),
            "seed_ids": [key for key, _ in rows[1:]],
            "coordinate_references": ["7CPK", "8Y1M"] if name == "XynR_WT" else [],
            "homolog_public_anchors": [] if name == "XynR_WT" else ["7CPK", "8Y1M", "8XY0"],
            "publication": PAPER,
        }
        manifest = manifests.setdefault(
            target_dir,
            {
                "source_url": SOURCE,
                "seed_sha256": digest(seed_path),
                "profile_sha256": digest(hmm_path),
                "pfam_accession": PFAM,
                "seed_rows": len(seed.sequences),
                "candidate_seed_rows": len(reviewed),
                "projection": "Profile match states from the reviewed public seed subset. Unpaired "
                "query positions retain query residues; homolog rows use gaps there.",
                "frozen_snapshot_manifest_sha256": view_manifest["snapshot_manifest_sha256"],
                "eligibility": "published industrial GH10 XynR experimental series",
                "tasks": {},
            },
        )
        manifest["tasks"][name] = task
        print(
            f"{name}: {len(rows)} A3M rows, {sum(bool(x) for x in support)}/{len(query)} "
            f"homolog-covered query coordinates, Neff={task['neff_identity_80pct']:.2f}"
        )
    for target_dir, manifest in manifests.items():
        (target_dir / "input_manifest.json").write_text(
            json.dumps(manifest, indent=2) + "\n",
            encoding="utf-8",
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("views", "seed", "profile", "output"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--formal-additional", action="store_true")
    args = parser.parse_args()
    run(args.views, args.seed, args.profile, args.output, args.formal_additional)
