"""Prepare local profile-seed alignments for confirmed glucose assay enzyme chains."""

import argparse
import gzip
import io
import json
from hashlib import sha256
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from build_report_views import digest
from mac_training_af2_public_msa import ALPHABET, identity_neff
from mac_training_baselines import read_table
from mac_training_gh10_msa import project
from mac_training_reference_catalogue import polymer_chains
from pyhmmer import easel, plan7
from verify_dataset import require

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "outputs/alkali-mac-training"
STUDY = "10.1128/AEM.71.6.3285-3293.2005"
SOURCE = "https://www.ebi.ac.uk/interpro/api/entry/pfam/PF13561/"
P40288 = "https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/P40288"
PFAM = "PF13561.14"
TARGETS = {
    "GlcDH_E170K": ("ct-787b35de2bbd34dc002056ce", (170, "E", "K")),
    "GlcDH_Q252L": ("ct-f5649bd343c362a08410dcd0", (252, "Q", "L")),
}
SEED_MEMBERS = frozenset(
    (
        "DHG_BACSU",
        "F9UP38_LACPL",
        "F9UP45_LACPL",
        "Q5NLU4_ZYMMO",
        "FABI_AQUAE",
        "D5UK16_CELFN",
        "F4GYL1_CELFA",
        "A0A3Q7F0H4_SOLLC",
        "A8HN44_CHLRE",
        "F4IKL5_ARATH",
        "A9U404_PHYPA",
        "B9HBS2_POPTR",
        "F6HZD8_VITVI",
        "I1JQV5_SOYBN",
        "M1CPL0_SOLTU",
        "M1CPL5_SOLTU",
    )
)


def json_read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def pinned_profile(source):
    xref = json_read(source / "P40288.interpro-pfam.json")
    require(
        {r["metadata"]["accession"] for r in xref["results"]} == {PFAM.split(".")[0]},
        "InterPro assignment for P40288 changed",
    )
    seed_path, model_path = source / "seed.download", source / "profile.download"
    with easel.MSAFile(
        io.BytesIO(gzip.decompress(seed_path.read_bytes())), format="stockholm"
    ) as f:
        seed = f.read()
    with plan7.HMMFile(io.BytesIO(gzip.decompress(model_path.read_bytes()))) as f:
        model = f.read()
    require(
        seed.accession == model.accession == PFAM and len(seed.sequences) == model.nseq == 230,
        "Expected matching versioned InterPro seed and profile",
    )
    reviewed = {
        name: "".join(c for c in aligned.upper() if c in ALPHABET)
        for name, aligned in zip(seed.names, seed.alignment, strict=True)
        if name.split("/", 1)[0] in SEED_MEMBERS
    }
    require(len(reviewed) == len(SEED_MEMBERS), "Reviewed sequence member list changed")
    return seed, model, reviewed


def approved_targets(views, reference):
    manifest = json_read(views / "views_manifest.json")
    cohort = {
        row["construct_id"]
        for row in read_table(views, "observations.csv", manifest)
        if row["model_eligible"] == "true"
        and row["study_id"].casefold() == STUDY.casefold()
        and row["family_id"] == "SDR"
    }
    constructs = {
        r["construct_id"]: r
        for r in read_table(views, "constructs.csv", manifest)
        if r["construct_id"] in cohort
    }
    crystal = MMCIF2Dict(str(reference))
    require(crystal["_entry.id"] == ["1GCO"], "Expected the independent 1GCO WT reference")
    parent = polymer_chains(crystal)["A"]
    result = {}
    for name, (cid, stated) in TARGETS.items():
        (chain,) = json.loads(constructs[cid]["chains_json"])
        sequence = chain["sequence"]
        require(
            sha256(sequence.encode()).hexdigest() == chain["sequence_sha256"]
            and len(sequence) == len(parent) == 261,
            f"{name}: inconsistent chain",
        )
        diffs = [
            (i, a, b) for i, (a, b) in enumerate(zip(parent, sequence, strict=True), 1) if a != b
        ]
        require(diffs == [stated], f"{name}: sequence differs from published variant definition")
        result[name] = chain
    return manifest, result


def run(views, source, reference, output):
    seed, model, reviewed = pinned_profile(source)
    view, targets = approved_targets(views, reference)
    projected = project(
        model, {name: chain["sequence"] for name, chain in targets.items()}, reviewed
    )
    output.mkdir(parents=True, exist_ok=True)
    tasks = {}
    for name, (rows, mapped_count) in projected.items():
        chain = targets[name]
        sequence = chain["sequence"]
        require(
            rows[0] == (name, sequence) and all(len(q) == len(sequence) for _, q in rows),
            "Public seed projection altered the full assayed chain coordinate axis",
        )
        path = output / f"{name}.a3m"
        path.write_text("".join(f">{key}\n{row}\n" for key, row in rows), encoding="ascii")
        support = [sum(row[i] != "-" for _, row in rows[1:]) for i in range(len(sequence))]
        tasks[name] = {
            "construct_id": TARGETS[name][0],
            "sequence_sha256": chain["sequence_sha256"],
            "a3m": path.name,
            "a3m_sha256": digest(path),
            "rows": len(rows),
            "query_residues": len(sequence),
            "mapped_profile_residues": mapped_count,
            "homolog_covered_residues": sum(bool(x) for x in support),
            "homolog_support_per_query_residue": support,
            "neff_identity_80pct": identity_neff([row for _, row in rows], 0.7 * mapped_count),
            "seed_ids": [key for key, _ in rows[1:]],
            "reference_pdb_for_mapping": "1GCO/A",
        }
    record = {
        "source_url": SOURCE + "?annotation=alignment:seed",
        "xref_url": P40288,
        "xref_sha256": digest(source / "P40288.interpro-pfam.json"),
        "seed_sha256": digest(source / "seed.download"),
        "profile_sha256": digest(source / "profile.download"),
        "pfam_accession": PFAM,
        "reference_sha256": digest(reference),
        "seed_rows": len(seed.sequences),
        "candidate_seed_rows": len(reviewed),
        "frozen_snapshot_manifest_sha256": view["snapshot_manifest_sha256"],
        "scope": "published glucose assay enzyme monomer geometry; assembly requires review",
        "publication": f"https://doi.org/{STUDY}",
        "tasks": tasks,
    }
    (output / "input_manifest.json").write_text(
        json.dumps(record, indent=2) + "\n", encoding="utf-8"
    )
    for name, task in tasks.items():
        print(name, task["rows"], task["homolog_covered_residues"], task["neff_identity_80pct"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--views", type=Path, default=WORK / "views")
    parser.add_argument("--source", type=Path, default=WORK / "structure-pilot-audit/public-sdr")
    parser.add_argument("--reference", type=Path, default=WORK / "structure/mmcif/1GCO.cif")
    parser.add_argument("--output", type=Path, default=WORK / "structure-pilot-audit/sdr-msa")
    options = parser.parse_args()
    run(options.views, options.source, options.reference, options.output)
