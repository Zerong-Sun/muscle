"""Run two independent single-chain AlphaFold2 pTM pilots locally on CPU."""

import argparse
import csv
import json
import os
import resource
import sys
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
from time import monotonic

from build_dataset import digest
from verify_dataset import require

TARGETS = {
    "Xyn11A_LC_WT": "ct-e7933eb5f63fede6dc96dd93",
    "Xyn11A_LC_E135R": "ct-c0c6e3d3868f2f34db47bda5",
}
STUDY = "10.1186/s12896-016-0310-9"
FORMAL_GH11_TARGETS = {
    "Xyn11A_LC_M52_C10": "ct-836324995c9cdd9f3049d823",
    "Xyn11A_LC_E135V": "ct-db89762f8cb4a9d1c21549c9",
}
FORMAL_GH10_TARGETS = {
    "XynR_T315S": "ct-4ade81827a14d256b071ef47",
    "XynR_T315N": "ct-74e18f1e138e09c0114e6904",
    "XynR_T315H": "ct-ed0080d974caf6ff4681e2f0",
}
FORMAL_SDR_TARGETS = {
    "GlcDH_E170K": "ct-787b35de2bbd34dc002056ce",
    "GlcDH_Q252L": "ct-f5649bd343c362a08410dcd0",
}
FORMAL_GH6_TARGETS = {
    "CtCel6A_FL_L173E_Y200F": "ct-016b0c4d5855cdbd4b338185",
    "CtCel6A_FL": "ct-b8953d002015d88fdf7fad4e",
    "CtCel6A_FL_Y200F": "ct-68d71676543e35cd5b42045c",
    "CtCel6A_FL_L173E": "ct-c0903b95a7918ee5aebda1a8",
}
FORMAL_GH13_TARGETS = {
    "AmyK38_R168P": "ct-58b864b41935c6e6cc8afb7e",
    "AmyK38_Y169P": "ct-6daf6af86a6debf9105cb963",
}
FORMAL_AMY707_TARGETS = {
    "Amy707_3156D": "ct-11f6f10b68ceb2d7047c954e",
    "Amy707_2170D": "ct-527616d920aee4bb90c3f4b9",
    "Amy707_4037D": "ct-64c5b0b1867a9c31edc54f69",
    "Amy707_3915D": "ct-65df621bbb825cb1d19b291e",
}
FORMAL_S8_TARGETS = {
    "BPN_M50F_I107V_K213R": "ct-0cd4bb5c5ffe4fab07f59602",
    "BPN_M50F": "ct-a25a88ba4314ffe2b8ad48fd",
}
FORMAL_S8_FOLLOWUP_TARGETS = {
    "ALPI_Y269A": "ct-33bdbf073a2f9caf27e37967",
    "ALPI_D266N": "ct-74ba2c5cc90309f782ab2d6b",
    "Sendai_N263D": "ct-7b80e2a03ac83714872919b2",
}
EXTRA_TARGETS = (
    FORMAL_GH10_TARGETS
    | FORMAL_GH11_TARGETS
    | FORMAL_SDR_TARGETS
    | FORMAL_GH6_TARGETS
    | FORMAL_GH13_TARGETS
    | FORMAL_AMY707_TARGETS
    | FORMAL_S8_TARGETS
    | FORMAL_S8_FOLLOWUP_TARGETS
)
TARGET_SCOPE = {
    **{name: (STUDY, "GH11", 244) for name in TARGETS | FORMAL_GH11_TARGETS},
    **{name: ("10.1038/s41598-024-57819-z", "GH10", 360) for name in FORMAL_GH10_TARGETS},
    **{name: ("10.1128/AEM.71.6.3285-3293.2005", "SDR", 261) for name in FORMAL_SDR_TARGETS},
    **{name: ("10.1007/s13205-022-03339-4", "GH6", 464) for name in FORMAL_GH6_TARGETS},
    **{name: ("10.5458/jag.54.77", "GH13", 480) for name in FORMAL_GH13_TARGETS},
    "Amy707_3156D": ("WO2019036721A2", "GH13", 483),
    "Amy707_2170D": ("WO2019036721A2", "GH13", 483),
    "Amy707_4037D": ("WO2019036721A2", "GH13", 483),
    "Amy707_3915D": ("WO2019036721A2", "GH13", 482),
    **{name: ("10.1093/protein/1.4.319", "S8", 275) for name in FORMAL_S8_TARGETS},
    "ALPI_Y269A": ("10.1046/j.1432-1033.2002.03153.x", "S8", 272),
    "ALPI_D266N": ("10.1046/j.1432-1033.2002.03153.x", "S8", 272),
    "Sendai_N263D": ("10.1046/j.1432-1033.2002.03153.x", "S8", 269),
}
NUM_RECYCLES = 1
SEED = 0
SENSITIVITY_TARGET = "Xyn11A_LC_WT"
SENSITIVITY_SEEDS = (1, 2)
SENSITIVITY_MSA_SHA256 = "10b656bb34a0329bf88affc5d1c5d0bd9bd8b0cdefaccb3236ae63a0e38efef2"


def network_denial(event, arguments):
    if event in {"socket.connect", "socket.getaddrinfo", "socket.gethostbyname"}:
        raise RuntimeError(f"Network unavailable during local structure inference ({event})")


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def pilot_inputs(views, targets=None):
    manifest = json.loads((views / "views_manifest.json").read_text(encoding="utf-8"))
    for table in ("observations.csv", "constructs.csv"):
        require(
            digest(views / table) == manifest["tables"][table]["sha256"],
            f"{table}: frozen input checksum differs",
        )
    cohort = {
        (row["construct_id"], row["study_id"], row["family_id"])
        for row in read_csv(views / "observations.csv")
        if row["model_eligible"] == "true"
    }
    by_id = {row["construct_id"]: row for row in read_csv(views / "constructs.csv")}
    chains = {}
    for name, construct in (targets or TARGETS).items():
        require(
            {**TARGETS, **EXTRA_TARGETS}.get(name) == construct,
            f"{name}: construct outside the approved pilot",
        )
        study, family, residues = TARGET_SCOPE[name]
        require((construct, study, family) in cohort, f"{name}: source cohort differs")
        (chain,) = json.loads(by_id[construct]["chains_json"])
        require(
            len(chain["sequence"]) == residues, f"{name}: expected complete {residues}-aa chain"
        )
        require(
            sha256(chain["sequence"].encode("ascii")).hexdigest() == chain["sequence_sha256"],
            f"{name}: sequence checksum differs",
        )
        chains[name] = chain
    return chains, manifest


def checked_alignments(msa_manifest, chains, snapshot):
    from Bio import SeqIO

    if msa_manifest is None:
        return {name: (f">{name}\n{chain['sequence']}\n", 1) for name, chain in chains.items()}
    meta = json.loads(msa_manifest.read_text(encoding="utf-8"))
    require(meta["frozen_snapshot_manifest_sha256"] == snapshot, "MSA snapshot differs")
    aligned = {}
    for name, chain in chains.items():
        record = meta["tasks"][name]
        filename = record["a3m"]
        require(Path(filename).name == filename, f"{name}: expected local A3M basename")
        path = msa_manifest.parent / filename
        require(digest(path) == record["a3m_sha256"], f"{name}: alignment checksum differs")
        rows = list(SeqIO.parse(path, "fasta"))
        require(
            record["sequence_sha256"] == chain["sequence_sha256"]
            and 2 <= len(rows) == record["rows"]
            and str(rows[0].seq) == chain["sequence"],
            f"{name}: alignment lacks the exact full query",
        )
        require(
            all(len(r.seq) == len(chain["sequence"]) for r in rows)
            and all(set(str(r.seq)) <= set("ACDEFGHIKLMNPQRSTVWYX-") for r in rows)
            and len({str(r.seq) for r in rows}) == len(rows),
            f"{name}: alignment must use unique projected query coordinates",
        )
        aligned[name] = path.read_text(encoding="ascii"), len(rows)
    return aligned


def matching_geometry(reference_path, sequence, structure):
    import numpy as np
    from Bio.Data.PDBData import protein_letters_3to1_extended
    from Bio.PDB import MMCIFParser

    crystal_model = MMCIFParser(QUIET=True, auth_residues=False, auth_chains=False).get_structure(
        "4IXL",
        reference_path,
    )[0]
    pos_ref = {}
    for residue in crystal_model["A"]:
        _, index, _ = residue.id
        if (
            1 <= index <= len(sequence)
            and "CA" in residue
            and protein_letters_3to1_extended.get(residue.resname) == sequence[index - 1]
        ):
            pos_ref[index - 1] = residue["CA"].coord
    indices = [i for i in sorted(pos_ref) if structure.atom_mask[i, 1] > 0]
    a = structure.atom_positions[indices, 1].astype(np.float64)
    b = np.array([pos_ref[i] for i in indices], dtype=np.float64)
    a -= a.mean(axis=0)
    b -= b.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    correction = np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))])
    rotated = a @ u @ correction @ vt
    return {
        "matched_ca_atoms": len(indices),
        "global_kabsch_ca_rmsd_angstrom": float(
            np.sqrt(np.mean(np.sum((rotated - b) ** 2, axis=1)))
        ),
    }


def main(root, msa_manifest=None, sensitivity_seed=None):
    requested = None
    seed = SEED
    baseline = None
    base = root / "af2-local"
    output = base if msa_manifest is None else msa_manifest.parent
    if sensitivity_seed is not None:
        require(msa_manifest is None, "Seed sensitivity uses only its frozen WT alignment")
        require(sensitivity_seed in SENSITIVITY_SEEDS, "Unsupported sensitivity seed")
        seed = sensitivity_seed
        source = root / "af2-public-msa"
        msa_manifest = source / "input_manifest.json"
        require(digest(msa_manifest) == SENSITIVITY_MSA_SHA256, "Frozen WT MSA manifest differs")
        baseline = json.loads((source / "pilot_results.json").read_text(encoding="utf-8"))
        requested = {SENSITIVITY_TARGET: TARGETS[SENSITIVITY_TARGET]}
        output = root / "af2-seed-sensitivity" / f"seed-{seed}"
    elif msa_manifest is not None:
        requested = {
            name: task["construct_id"]
            for name, task in json.loads(msa_manifest.read_text(encoding="utf-8"))["tasks"].items()
        }
        require(requested, "No checked public alignments selected")

    os.environ["JAX_PLATFORMS"] = "cpu"
    sys.addaudithook(network_denial)
    import jax
    import numpy as np
    from alphafold.common import protein
    from alphafold.model import config, model
    from colabfold.alphafold.models import get_model_haiku_params
    from colabfold.batch import build_monomer_feature, mk_mock_template

    weights = base / "weights"
    weight_manifest = json.loads((base / "weight_manifest.json").read_text(encoding="utf-8"))
    parameter = weights / "params" / "params_model_1_ptm.npz"
    require(digest(parameter) == weight_manifest["member_sha256"], "AF2 model checksum differs")
    chains, manifest = pilot_inputs(root / "views", requested)
    alignments = checked_alignments(msa_manifest, chains, manifest["snapshot_manifest_sha256"])
    msa_depth = max(depth for _, depth in alignments.values())
    platform = jax.devices()[0].platform
    require(platform == "cpu", f"Unexpected JAX inference platform {platform}")
    settings = {
        "snapshot_manifest_sha256": manifest["snapshot_manifest_sha256"],
        "weights": weight_manifest,
        "platform": platform,
        "versions": {
            name: version(name) for name in ("colabfold", "alphafold-colabfold", "jax", "jaxlib")
        },
        "model_preset": "model_1_ptm",
        "requested_recycles": NUM_RECYCLES,
        "msa_depth": msa_depth,
        "templates": False,
        "relaxation": False,
        "inference_network_blocked": True,
    }
    if baseline is not None:
        require(
            baseline["seed"] == SEED
            and baseline["msa_input_manifest_sha256"] == SENSITIVITY_MSA_SHA256
            and all(baseline[key] == value for key, value in settings.items()),
            "Seed sensitivity settings differ from the existing seed-0 run",
        )
        output.mkdir(parents=True, exist_ok=False)
    start = monotonic()
    cfg = config.model_config("model_1_ptm")
    cfg.data.common.use_templates = False
    cfg.data.common.reduce_msa_clusters_by_max_templates = False
    cfg.data.common.max_extra_msa = 1
    cfg.data.eval.max_msa_clusters = msa_depth
    cfg.data.common.num_recycle = NUM_RECYCLES
    cfg.model.num_recycle = NUM_RECYCLES
    cfg.model.embeddings_and_evoformer.template.enabled = False
    cfg.model.global_config.bfloat16 = False
    cfg.model.heads.distogram.weight = 0.0
    cfg.model.heads.masked_msa.weight = 0.0
    cfg.model.heads.experimentally_resolved.weight = 0.0
    params = get_model_haiku_params(
        model_type="alphafold2_ptm",
        model_number=1,
        data_dir=str(weights),
        use_fuse=True,
    )
    runner = model.RunModel(cfg, params)
    loading_time = monotonic() - start
    print(f"model loaded in {loading_time:.2f}s; JAX device {platform}", flush=True)
    tasks = []
    for name, chain in chains.items():
        sequence = chain["sequence"]
        alignment, depth = alignments[name]
        target = output / name
        target.mkdir(parents=True, exist_ok=True)
        target.joinpath(f"{name}.a3m").write_text(alignment, encoding="ascii")
        before = monotonic()
        raw = build_monomer_feature(
            sequence,
            alignment,
            mk_mock_template(sequence),
        )
        feature = runner.process_features(raw, random_seed=seed)
        require(np.asarray(raw["msa"]).shape[0] == depth, f"{name}: unexpected alignment depth")
        elapsed_features = monotonic() - before
        progress = []
        inference_start = monotonic()

        def recycle_progress(
            result, recycle, name=name, progress=progress, inference_start=inference_start
        ):
            elapsed = monotonic() - inference_start
            progress.append({"recycle": recycle, "seconds_since_inference_start": elapsed})
            print(f"{name} recycle {recycle} finished after {elapsed:.2f}s", flush=True)

        result, recycle = runner.predict(feature, random_seed=seed, callback=recycle_progress)
        inference = monotonic() - inference_start
        plddt = np.asarray(result["plddt"], dtype=np.float32)
        pae = np.asarray(result["predicted_aligned_error"], dtype=np.float32)
        require(
            plddt.shape == (len(sequence),)
            and np.isfinite(plddt).all()
            and np.all((plddt >= 0) & (plddt <= 100)),
            f"{name}: invalid pLDDT",
        )
        require(
            pae.shape == (len(sequence), len(sequence))
            and np.isfinite(pae).all()
            and np.all(pae >= 0),
            f"{name}: invalid PAE",
        )
        b_factors = np.repeat(plddt[:, None], 37, axis=-1)
        structure = protein.from_prediction(feature, result, b_factors=b_factors)
        require(np.isfinite(structure.atom_positions).all(), f"{name}: invalid coordinates")
        require(
            int((structure.atom_mask[:, 1] > 0).sum()) == len(sequence),
            f"{name}: incomplete Cα coverage",
        )
        structure_file = target / "unrelaxed.pdb"
        structure_file.write_text(protein.to_pdb(structure), encoding="ascii")
        score = {
            "plddt": [float(value) for value in plddt],
            "pae": pae.tolist(),
            "ptm": float(result["ptm"]),
        }
        score_file = target / "confidence.json"
        score_file.write_text(json.dumps(score, allow_nan=False) + "\n", encoding="utf-8")
        item = {
            "task": name,
            "construct_id": chain["construct_id"],
            "sequence_sha256": chain["sequence_sha256"],
            "residues": len(sequence),
            "feature_seconds": elapsed_features,
            "inference_seconds": inference,
            "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "recycles_completed": int(recycle),
            "recycle_timing": progress,
            "ptm": score["ptm"],
            "plddt_mean": float(plddt.mean()),
            "fraction_plddt_ge_70": float(np.mean(plddt >= 70)),
            "ca_coverage": float(np.mean(structure.atom_mask[:, 1] > 0)),
            "artifacts_sha256": {f.name: digest(f) for f in (structure_file, score_file)},
        }
        if name == "Xyn11A_LC_WT":
            reference = root / "structure" / "mmcif" / "4IXL.cif"
            item["independent_reference_4ixl_A"] = matching_geometry(reference, sequence, structure)
            item["independent_reference_4ixl_A"]["coordinate_sha256"] = digest(reference)
        tasks.append(item)
        print(json.dumps(item, allow_nan=False), flush=True)
        summary = {
            **settings,
            "params_load_seconds": loading_time,
            "seed": seed,
            "completed": len(tasks),
            "attempted": len(chains),
            "tasks": tasks,
        }
        if msa_manifest is not None:
            summary["msa_input_manifest_sha256"] = digest(msa_manifest)
        (output / "pilot_results.json").write_text(
            json.dumps(summary, indent=2, allow_nan=False) + "\n",
            encoding="utf-8",
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training_root", type=Path)
    setup = parser.add_mutually_exclusive_group()
    setup.add_argument("--msa-manifest", type=Path)
    setup.add_argument("--sensitivity-seed", type=int, choices=SENSITIVITY_SEEDS)
    args = parser.parse_args()
    main(args.training_root, args.msa_manifest, args.sensitivity_seed)
