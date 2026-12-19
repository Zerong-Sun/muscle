"""Assemble the local read-only research snapshot, keeping process data separate."""

import hashlib
import json
from pathlib import Path

import duckdb

ROOT = Path(__file__).resolve().parents[2]
SOURCE = Path(__file__).resolve().parent
DOC = ROOT / "prd/alkali"
BASE = ROOT / "outputs/alkaliprotein/ligand-2026-12-15"
OLD = BASE.parent / "ch1-stage2-2026-12-14"
COMPUTE = BASE / "compute"
S2 = BASE / "stage2"
S3 = BASE / "stage3"
DATABASE = BASE / "ligand_research.duckdb"
CSV = {
    "screen_181": (S2 / "reconciled.csv", 1995),
    "contrasts_181": (S2 / "comparators.csv", 13),
    "sensitivity_max_181": (S2 / "max_sensitivity.csv", 4),
    "support_181": (S2 / "support_decomposition.csv", 68),
    "geometry_181": (S2 / "geometry_deltas.csv", 16),
    "solvent_181": (S2 / "exposure.csv", 56),
    "exploratory_fab_181": (S2 / "fab_exploratory_distances.csv", 28),
    "supplier_evidence": (DOC / "ligand_stage3_sources_2026-12-15.csv", 27),
    "initial_registry": (DOC / "ligand_optimization_stage1_references_2026-12-14.csv", 13),
}
JSON_DOCS = {
    "historical_181": S2 / "history_with_qualifiers.json",
    "monomer_summary": S2 / "monomer_comparison.json",
    "fab_quality": S2 / "fab_quality.json",
    "fold_reciprocity": S2 / "reciprocity.json",
    "screen_summary": S2 / "review.json",
    "commercial_summary": S3 / "public_comparison.json",
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def index_snapshot():
    """Store observed literature, predictions, and metadata in different tables."""
    tables = {}
    with duckdb.connect(str(DATABASE)) as con:
        con.execute("BEGIN TRANSACTION")
        for name, (path, n) in CSV.items():
            con.execute(
                f"CREATE OR REPLACE TABLE {name} AS SELECT * FROM read_csv(?, sample_size=-1)",
                [str(path)],
            )
            if name in ("screen_181", "contrasts_181", "sensitivity_max_181"):
                for field in ("rosetta_fold_ddg", "binding_ddg", "maskrgnn", "measured_post_DBC10"):
                    con.execute(f"ALTER TABLE {name} ALTER COLUMN {field} TYPE DOUBLE")
            tables[name] = con.execute(f"SELECT count(*) FROM {name}").fetchone()[0]
            if tables[name] != n:
                raise ValueError(name)
        con.execute(
            "CREATE OR REPLACE TABLE evidence_files(section VARCHAR, content JSON, sha256 VARCHAR)"
        )
        for name, path in JSON_DOCS.items():
            con.execute(
                "INSERT INTO evidence_files VALUES (?,?,?)", [name, path.read_text(), sha(path)]
            )
        con.execute(
            """CREATE OR REPLACE TABLE historical_endpoint AS
            SELECT construct_id, endpoint, sequence_status, reported_retention_pct,
            reported_retention_bound_pct, retention_relation, flags, locator
            FROM read_json_auto(?)""",
            [str(JSON_DOCS["historical_181"])],
        )
        summary = con.execute("""SELECT count(*),count(reported_retention_pct),
            count(reported_retention_bound_pct) FROM historical_endpoint""").fetchone()
        if summary != (20, 16, 3):
            raise ValueError("Missing historical qualifiers")
        tables["historical_endpoint"] = summary[0]
        tables["evidence_files"] = len(JSON_DOCS)
        con.execute("COMMIT")
    with duckdb.connect(str(DATABASE), read_only=True) as con:
        check = con.execute("""SELECT count(DISTINCT change),sum(chem::int),
            count(*) FILTER (WHERE chem AND "local" AND "full"),
            count(*) FILTER (WHERE chem AND "local" AND "full" AND fold_full_max < 0),
            count(binding_ddg),count(measured_post_DBC10) FROM screen_181""").fetchone()
        if check != (1995, 418, 8, 7, 0, 0):
            raise ValueError("Data replay failed")
    return tables


def manifest(tables):
    previous = json.loads((OLD / "run_manifest.json").read_text())
    for group in ("inputs", "outputs"):
        for p, val in previous[group].items():
            if sha(ROOT / p) != val:
                raise ValueError(p)
    files = [
        DATABASE,
        BASE / "report.html",
        OLD / "run_manifest.json",
        OLD / "2FO7_tpr_projection.pdb",
        OLD / "2HYZ_tpr_projection.pdb",
        OLD / "2FO7.pdb",
        OLD / "2HYZ.pdb",
        *(ROOT / path for group in ("inputs", "outputs") for path in previous[group]),
        *S2.rglob("*.csv"),
        *S2.rglob("*.json"),
        *S2.rglob("*.npz"),
        *S3.glob("*.json"),
        *S3.glob("*.csv"),
        *BASE.glob("boltz_results_*/predictions/*/*"),
        *COMPUTE.glob("*.py"),
        *COMPUTE.glob("*.yaml"),
        *COMPUTE.glob("contrasts/*.yaml"),
        *COMPUTE.glob("*.whl"),
        COMPUTE / "1N8Z.pdb",
        COMPUTE / "ccd.pkl",
        COMPUTE / "boltz1_conf.ckpt",
        *(
            COMPUTE / "ThermoMPNN" / f
            for f in (
                "config.yaml",
                "transfer_model.py",
                "protein_mpnn_utils.py",
                "models/thermoMPNN_default.pt",
                "vanilla_model_weights/v_48_020.pt",
                "model_utils.py",
            )
        ),
        *SOURCE.glob("ch1_stage2_*.py"),
        SOURCE / "ligand_stage3.py",
        Path(__file__).resolve(),
        SOURCE / "alkali_lability_score.py",
        SOURCE / "alkali_structure_protection.py",
        SOURCE / "alkali_physchem_structure.py",
        SOURCE / "alkali_deamidation_coefficient.py",
        *SOURCE.glob("mechanisms/*.py"),
        *SOURCE.glob("validation/mechanisms/*.json"),
        SOURCE / "validation/deamidation_coefficient_model.json",
        SOURCE / "mechanism_library/catalog.csv",
        *DOC.glob("ligand_optimization_*2026-12-1[45].md"),
        DOC / "ligand_stage3_sources_2026-12-15.csv",
        DOC / "ligand_optimization_stage1_references_2026-12-14.csv",
        ROOT / "tests/test_ch1_stage2_review.py",
        ROOT / "tests/test_ligand_stage3.py",
    ]
    data = {
        "date": "2026-12-15",
        "scope": "Synthetic 181 TPR window only and commercial readouts",
        "clinical_or_project_measurements": 0,
        "tables": tables,
        "thermompnn": "370f76ec62bd929f7425e311d8df04a0d094990f",
        "boltz": "1.0.0 CPU, single sequence, no potentials, two draws, seed 413",
        "monomer": {"sampling_steps": 75, "recycling_steps": 2},
        "complex": {
            "sampling_steps": 50,
            "recycling_steps": 1,
            "A": "181",
            "B": "1N8Z:A",
            "C": "1N8Z:B",
        },
        "proteinmpnn": {"seed": 413, "repeats": 8, "weights": ["v_48_010", "v_48_020"]},
        "sha256": {str(p.relative_to(ROOT)): sha(p) for p in sorted(set(files)) if not p.is_dir()},
    }
    (BASE / "manifest.json").write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    t = index_snapshot()
    manifest(t)
    print(json.dumps(t))
