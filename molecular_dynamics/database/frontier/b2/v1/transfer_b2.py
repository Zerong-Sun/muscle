"""Link B2 to frozen A2 parents and export unweighted development starts for review."""

import sys
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from common import DESIGN, HERE, INT, digest, table
from validate_b2 import rows

A2 = INT.parent / "a2/v1/results/2026-12-29/run-01/records.parquet"


def transfer(root, destination):
    parents = pq.read_table(A2, filters=[("kind", "=", "preparation")])
    a2 = {r["record_id"]: r for r in parents.to_pylist()}
    batches, lookup = {}, {}
    for dataset in ("proposals", "segments"):
        t = pq.read_table(root / (dataset + ".parquet"))
        assert all(t.schema.field(f.name).type == f.type for f in parents.schema)
        batches[dataset] = t.to_pylist()
    candidates = batches["proposals"]
    linked = []
    with np.load(INT / "results/conformations.npz") as data:
        for n in DESIGN["domains"]:
            rid = f"internal/{n}/prep"
            assert a2[rid]["array_key"] == n + "_initial"
            with np.load(HERE / "inputs" / f"{n}.npz") as f:
                np.testing.assert_array_equal(f["x0"][f["ca"]], data[n + "_initial"])
            count = sum(r["domain"] == n for r in candidates)
            linked.append(
                dict(
                    domain=n,
                    parent_id=rid,
                    sequence_hash=a2[rid]["sequence_hash"],
                    source=a2[rid]["data_path"],
                    array_key=n + "_initial",
                    input_sha256=digest(HERE / "inputs" / f"{n}.npz"),
                    candidates=count,
                    source_split=a2[rid]["split"],
                    b2_split="development",
                )
            )
    table(destination / "parents.csv", linked)
    hashes = {}
    for name, batch in batches.items():
        for r in batch:
            assert r["record_id"] not in lookup
            parent = (a2 if name == "proposals" else lookup)[r["parent_id"]]
            for key in (
                "domain",
                "sequence",
                "sequence_hash",
                "residue_map",
                "chain",
                "root_id",
                "temperature_K",
                "coordinate_unit",
                "force_field",
                "solvent",
            ):
                assert r[key] == parent[key], (key, r["record_id"])
            assert r["coordinate_unit"] == "nm" and r["ph"] is None and r["ph_missing"]
            assert not any(r[k] for k in ("valid_population", "valid_time", "valid_force"))
            assert r["transition_time_ps"] is None and r["weight"] is None
            assert r["valid_structure"] == bool(r["eligible"] and not r["rejection_reason"])
            lookup[r["record_id"]] = r
            if not r["data_path"]:
                assert not r["valid_structure"]
                continue
            path = root / r["data_path"]
            if path not in hashes:
                hashes[path] = digest(path)
            assert r["source_sha256"] == hashes[path]
            assert r["array_key"] == "ca_xyz"
            if name == "segments":
                assert r["frame_steps"] == list(range(20, r["steps"] + 1, 20))
                assert len(r["frame_steps"]) == r["frames"]
                with np.load(path) as data:
                    assert data["ca_xyz"].shape == (r["frames"], len(r["sequence"]), 3)
            else:
                assert r["offset"] == r["id"] and r["frames"] == 1
    leads = []
    for r in rows(root, "replicated"):
        if r["step"] != "500" or not int(r["same_group"]):
            continue
        rid = f"b2/v1/{r['domain']}/{r['seed']}/{r['pool']}/{r['id']}"
        md = lookup[rid + "/md"]
        assert md["valid_structure"] and lookup[rid]["valid_structure"]
        start = md["data_path"]
        with np.load(root / start) as data:
            from hashlib import sha256

            assert sha256(data["placed"].tobytes()).hexdigest() == r["placed_sha256"]
        k = int(r["index"])
        leads.append(
            dict(
                record_id=rid,
                **r,
                data_path=start,
                array_key="placed",
                coordinate_unit="nm",
                topology=f"../../../../internal/data/{r['domain']}.pdb",
                replica_1=f"challenge/case_{k:03d}_1.npz",
                replica_2=f"challenge/case_{k:03d}_2.npz",
                split="development",
                valid_structure=True,
                valid_population=False,
                valid_time=False,
                valid_force=False,
                state="unknown",
            )
        )
    table(destination / "review.csv", leads)


if __name__ == "__main__":
    path = Path(sys.argv[1])
    transfer(path, path)
