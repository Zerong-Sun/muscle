"""Local, separate v11 evidence tables. No sequence export and no implicit MD join."""

import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import duckdb
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[5]
DB = ROOT / "outputs/properties/v11/local/properties.duckdb"
AUDIT = "experiment_audit.json"
ASSAYS = "assays"
LITERATURE = "v11_md_observations"
# Deliberately allowlist fields. Ignore new columns until the source is reviewed.
FIELDS = {
    ASSAYS: """
        observation_id, study_id, source_url, source_locator, rights_basis, group_id,
        family_id, parent_id, construct_id, batch_id, exposure_id, readout_id, task_id,
        ph, temperature_c, duration_h, pressure_mpa, unit, denominator, "lower", "upper",
        md_run_id, md_contact_fraction, sha256(sequence) AS sequence_hash,
        ph IS NULL AS ph_missing, temperature_c IS NULL AS temperature_missing
    """,
    LITERATURE: """
        pmcid, body_source, material, simulation_K, nominal_assay_C, duration_ns,
        endpoint, unit, "value", reported_plus_minus, assay_source, status,
        NULL::VARCHAR AS sequence_hash, NULL::VARCHAR AS md_run_id
    """,
}


def _digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _snapshot(db):
    digest = _digest(db)
    with duckdb.connect(str(db), read_only=True) as source:
        columns = {r[0].lower() for r in source.execute("DESCRIBE v11_md_observations").fetchall()}
        if columns.intersection(
            {"sequence", "sequence_hash", "run_id", "md_run_id", "md_contact_fraction"}
        ):
            raise ValueError("Unreviewed literature linkage columns")
        if source.execute("""
            SELECT count(*) FROM assays
            WHERE md_run_id IS NOT NULL OR md_contact_fraction IS NOT NULL
               OR sequence IS NULL OR NOT regexp_full_match(sequence, '[A-Z]+')
               OR "upper" < "lower"
        """).fetchone()[0]:
            raise ValueError("Unreviewed MD linkage, sequence or assay bounds")
        sequences = {
            s for (s,) in source.execute("SELECT DISTINCT sequence FROM assays").fetchall()
        }
        tables = {}
        for name, fields in FIELDS.items():
            result = source.execute(
                f"SELECT {fields}, false AS dynamic_join_allowed FROM {name} ORDER BY ALL"
            )
            tables[name] = (
                result.to_arrow_table()
                if hasattr(result, "to_arrow_table")
                else result.fetch_arrow_table()
            )
    if _digest(db) != digest:
        raise ValueError("The input changed while being read")
    assays, papers = (tables[t].to_pylist() for t in (ASSAYS, LITERATURE))
    for rows, keys in [
        (assays, ("observation_id", "source_url", "source_locator", "unit")),
        (papers, ("pmcid", "body_source", "assay_source", "material", "endpoint", "unit")),
    ]:
        if not rows or any(not (r[key] or "").strip() for r in rows for key in keys):
            raise ValueError("Missing evidence, provenance or units")
        if any(
            seq in v.upper()
            for r in rows
            for v in r.values()
            if isinstance(v, str)
            for seq in sequences
        ):
            raise ValueError("Source sequence present in a metadata field")
    if len({r["observation_id"] for r in assays}) != len(assays):
        raise ValueError("Duplicate observation ID")
    if any(r["status"] != "not_run_linked" for r in papers):
        raise ValueError("Unreviewed literature MD linkage")
    if len({tuple(r.values()) for r in papers}) != len(papers):
        raise ValueError("Duplicate literature record")
    summary = {
        "input_sha256": digest,
        "assays": len(assays),
        "sequence_hashes": len({r["sequence_hash"] for r in assays}),
        "groups": len({r["group_id"] for r in assays if r["group_id"] is not None}),
        "unresolved_rights": sum(r["rights_basis"] in (None, "", "unresolved") for r in assays),
        "md_run_ids": sum(r["md_run_id"] is not None for r in assays),
        "md_contact_fractions": sum(r["md_contact_fraction"] is not None for r in assays),
        "literature_observations": len(papers),
        "papers": len({r["pmcid"] for r in papers}),
        "not_run_linked": len(papers),
    }
    return tables, summary


def _check(out, tables, summary):
    hashes = {}
    for name, table in tables.items():
        path = out / f"{name}.parquet"
        if path.is_symlink() or path.stat().st_mode & 0o222:
            raise ValueError(f"Expected read-only file: {path.name}")
        if not pq.ParquetFile(path).read().equals(table):
            raise ValueError(f"Source mismatch: {path.name}")
        hashes[path.name] = _digest(path)
    return dict(summary, parquet_sha256=hashes)


def _verify(out, tables, summary):
    path = out / AUDIT
    if path.is_symlink() or path.stat().st_mode & 0o222:
        raise ValueError("Expected read-only audit")
    checked = _check(out, tables, summary)
    if json.loads(path.read_text()) != checked:
        raise ValueError("Audit mismatch")
    return checked


def verify(db: Path, out: Path) -> dict:
    """Re-read both projections and compare row values, schema and file digests."""
    return _verify(out, *_snapshot(db))


def export(db: Path, out: Path) -> dict:
    """Write only new, owner-readable files. Repeating a run verifies its snapshot."""
    tables, summary = _snapshot(db)
    if (out / AUDIT).exists():
        return _verify(out, tables, summary)
    out.mkdir(mode=0o700, parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as tmp:
        stage = Path(tmp)
        for name, table in tables.items():
            path = stage / f"{name}.parquet"
            if (out / path.name).exists():
                raise FileExistsError(f"Incomplete run: {out}")
            pq.write_table(table, path)
            path.chmod(0o400)
        audit = _check(stage, tables, summary)
        (stage / AUDIT).write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
        (stage / AUDIT).chmod(0o400)
        for filename in [*audit["parquet_sha256"], AUDIT]:
            (out / filename).hardlink_to(stage / filename)
    return _verify(out, tables, summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, default=DB)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    print(json.dumps((verify if args.verify else export)(args.db, args.out), indent=2))
