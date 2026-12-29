"""Map A2 records to release components without fitting on additional observations."""

from collections import defaultdict

from .groups import INPUT
from .prepare import BASE, rows, sha

SOURCE = BASE / "a2/v1/results/2026-12-29/run-01/records.parquet"
FIELDS = (
    "record_id",
    "run_id",
    "root_id",
    "parent_structure",
    "parent_id",
    "sequence_hash",
    "family",
    "topology",
    "temperature_K",
    "kind",
    "velocity_seed",
    "split",
    "valid_structure",
    "valid_time",
)


def check_ancestry(records):
    roots = {r["record_id"]: r["root_id"] for r in records}
    if len(roots) != len(records):
        raise ValueError("duplicate record")
    runs, seqs = {}, {}
    for r in records:
        d = r["root_id"]
        if (
            r["parent_structure"] != d
            or (r["parent_id"] and roots.get(r["parent_id"]) != d)
            or runs.setdefault(r["run_id"], d) != d
            or seqs.setdefault(r["sequence_hash"], d) != d
        ):
            raise ValueError("shared ancestry across roots")


def summarize(index):
    import pyarrow.parquet as parquet

    items = parquet.read_table(SOURCE, columns=list(FIELDS)).to_pylist()
    check_ancestry(items)
    panel = {r["domain"]: r for r in rows(INPUT / "panel.csv")}
    labels = {r["domain"]: r["component"] for r in index if r["role"] == "train"}
    grouped = defaultdict(list)
    for r in items:
        d = r["root_id"]
        if r["split"] != "regression" or (d not in labels and d != "villin"):
            raise ValueError("A2 membership changed")
        if d in labels and (
            panel[d]["sequence_sha256"] != r["sequence_hash"]
            or any(panel[d][k] != r[k] for k in ("topology", "family"))
        ):
            raise ValueError("A2 ancestry changed")
        grouped[d].append(r)
    result = []
    for d, batch in sorted(grouped.items()):
        refs = [r for r in batch if r["kind"] == "reference" and d in labels]
        if d in labels and (
            sorted(r["velocity_seed"] for r in refs) != [21901, 21902]
            or not all(
                r["temperature_K"] == 320 and r["valid_structure"] and r["valid_time"] for r in refs
            )
        ):
            raise ValueError("invalid training or control reference")
        used = {r["velocity_seed"]: r["record_id"] for r in refs}
        result.append(
            dict(
                root=d,
                component=labels.get(d, "excluded_unknown_CATH"),
                records=len(batch),
                runs=len({r["run_id"] for r in batch}),
                derived=sum(bool(r["parent_id"]) for r in batch),
                fit=used.get(21901),
                velocity=used.get(21902),
                source_sha256=sha(SOURCE),
            )
        )
    if len(items) != 5128 or set(grouped) != set(labels) | {"villin"}:
        raise ValueError("incomplete A2 group map")
    return result
