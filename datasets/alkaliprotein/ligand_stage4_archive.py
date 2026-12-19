"""Write a separate, traceable project snapshot after rechecking one registered comparison."""

import argparse
import json
import os
import tempfile
from pathlib import Path

import duckdb

if __package__:
    from . import ligand_stage34 as snapshot
else:
    import ligand_stage34 as snapshot


def archive(directory, observations, registry, spec, output, review_ref, costs=None):
    stage = snapshot.stage4
    if not stage._present(review_ref):
        raise ValueError("Provide an external review record")
    if output.exists():
        raise FileExistsError(output)
    base = directory / "ligand_stage34.duckdb"
    paths = {"observations": observations, "registry": registry, "spec": spec, "evidence": base}
    if costs:
        paths["costs"] = costs
    hashes = {k: stage.file_hash(p) for k, p in paths.items()}
    inputs = {
        k: stage.BASE.read(p)
        for k, p in paths.items()
        if k in ("observations", "registry", "costs")
    }
    protocol = json.loads(spec.read_text())
    result = stage.review(**inputs, spec=protocol)
    if result["status"] == "hold_incomplete_or_failed":
        # Preserve record status and all data as received. No approved observations are inferred.
        result["observations_validated"] = False
    encoded = json.dumps(result, ensure_ascii=False, allow_nan=False)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        path = Path(tmp) / "run.duckdb"
        path.write_bytes(base.read_bytes())
        if stage.file_hash(path) != hashes["evidence"]:
            raise ValueError("Snapshot changed")
        with duckdb.connect(str(path)) as db:
            for table in (
                "project_decision",
                "project_registry",
                "project_ledger",
                "project_observations",
            ):
                if db.execute(f"select count(*) from {table}").fetchone()[0]:
                    raise ValueError("Not a clean evidence snapshot")
            db.execute(
                "create table run_specification as select ?::json as protocol",
                [json.dumps(protocol)],
            )
            for name, rows in inputs.items():
                table = "project_" + ("ledger" if name == "costs" else name)
                keys = [item[0] for item in db.execute(f"describe {table}").fetchall()]
                if any(set(r) - set(keys) for r in rows):
                    raise ValueError("Unexpected fields in " + name)
                stmt = f"insert into {table} values (" + ",".join(["?"] * len(keys)) + ")"
                db.executemany(stmt, [[row.get(k) or None for k in keys] for row in rows])
            db.execute(
                "insert into project_decision values (?,?,?,?)",
                [protocol["family"], review_ref, json.dumps(hashes), encoded],
            )
        if hashes != {k: stage.file_hash(p) for k, p in paths.items()}:
            raise ValueError("Changed input")
        with duckdb.connect(str(path), read_only=True) as db:
            if (
                json.loads(db.execute("select result from project_decision").fetchone()[0])
                != result
            ):
                raise ValueError("Readback mismatch")
        os.link(path, output)
    return result["status"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("directory", "observations", "registry", "spec", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--costs", type=Path)
    parser.add_argument("--review-ref", required=True)
    print(archive(**vars(parser.parse_args())))
