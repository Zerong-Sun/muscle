"""Public handoff regression tests. Corruptions are confined to temporary copies."""

import csv
import json
from pathlib import Path

import c3_handoff as audit
import pytest


def read(path: Path):
    with path.open() as f:
        return list(csv.DictReader(f))


def test_current_handoff_and_replay(tmp_path):
    out = tmp_path / "first"
    r = audit.run(out)
    assert r == audit.run(tmp_path / "replay")
    assert r["status"] == "verified_withheld" and r["valid_physical_time"] is False
    assert len(r["source_sha256"]) == len(audit.FILES)
    assert r["a2_records"] == 5128 and r["a2_within_segment"] == 735
    assert r["a2_merged_records"] == 6673 and r["a2_new_valid_time"] == 0
    assert r["b1_conditions"] == r["c4_withheld"] == 26 and r["b1_records"] == 127
    assert r["b3_cases"] == 12 and r["b3_nominations"] == 676
    assert r["b3_v2_local_rows"] == 48 and r["b3_v2_status"]["supported"] == 4
    assert r["b3_v2_validation_counts"] == {"dev-local": 416, "hold-base": 639, "hold-local": 883}
    assert r["b3_v2_validation_rows"] == 1938 and r["b3_v2_validation_valid_time"] == 0
    for name, n in [
        ("a2", 5128),
        ("conditions", 26),
        ("b3_v1", 12),
        ("b3_v2", 48),
        ("b3_validation", 3),
    ]:
        path = out / f"{name}.csv"
        assert r["output_sha256"][path.name] == audit.digest(path.read_bytes())
        rows = read(path)
        assert len(rows) == n
        assert all(row["valid_physical_time"] == "False" and row["reason"] for row in rows)
    cases = {row["case"]: row for row in read(out / "conditions.csv")}
    assert cases["villin"]["a2_valid_time"] == "2"
    assert cases["villin"]["c3_release_time"] == ""
    assert cases["1kwgA03_320K"]["reason"] == "continuous_only"
    with pytest.raises(FileExistsError):
        audit.run(out)


@pytest.mark.parametrize("key", ["a2", "conditions", "review", "search", "local", "missing"])
def test_reject_missing_changed_or_ambiguous_data(tmp_path, key):
    for name, rel in audit.FILES.items():
        path = tmp_path / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        data = (audit.ROOT / rel).read_bytes()
        if key == "missing" and name == "meta":
            continue
        if name == key:
            if name in ("a2", "review"):
                data += b"!"
            else:
                rows = read(audit.ROOT / rel)
                if name == "conditions":
                    rows[0]["c3_release_time"] = "True"
                else:
                    rows[0]["valid_time"] = ""
                audit.write(path, rows)
                continue
        path.write_bytes(data)
    out = tmp_path / "check"
    with pytest.raises((FileNotFoundError, ValueError)):
        audit.run(out, tmp_path)
    report = json.loads((out / "handoff.json").read_text())
    assert report["status"] == "incomplete" and report["valid_physical_time"] is False
    assert report["error"]
    assert read(out / "costs.csv")[0]["status"] == "incomplete"


@pytest.mark.parametrize("bad", [b"True", b"unknown", b"", b"False\nFalse"])
def test_validation_requires_all_rows_explicitly_withheld(tmp_path, bad):
    data = {name: b"valid_time\n" + b"False\n" * count for name, count in audit.VALIDATIONS.items()}
    data["hold-local"] = data["hold-local"].replace(b"False", bad, 1)
    with pytest.raises(ValueError, match="hold-local"):
        audit.validations(data, {}, tmp_path)
