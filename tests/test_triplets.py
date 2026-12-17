from pathlib import Path

import duckdb
import pytest

from properties.triplets import K, audit, contrasts, nist, walton


def test_one_axis():
    ctx = '{"design":"a","glucose_m":0,"lux":0,"tbhp_pct":0}'
    hi = ("a", 7, 25, 1, ctx)
    lo = ("b", 5, 25, 1, ctx)
    assert list(contrasts([hi, lo])) == [(K, "b", "a", "ph", False)]
    assert list(contrasts([hi, ("c", 5, 37, 1, ctx)])) == []
    assert list(contrasts([hi, ("c", 5, 25, 2, ctx)])) == []
    assert list(contrasts([hi, ("c", 7, 37, 1, ctx.replace('"a"', '"b"'))])) == [
        (K, "a", "c", "temperature_c", True)
    ]


def test_walton_skips_fractions(monkeypatch):
    def table(path, idx):
        return [[]] * (1 if idx == 4 else 2) + [
            ["Ref", "1"],
            ["Peak 1", "2"],
            ["110% ICH", str(idx)],
        ]

    monkeypatch.setattr("properties.triplets.table", table)
    rows = list(walton(Path(".")))
    assert len(rows) == 2
    assert rows[1][6:9] == (4, 2, 3)


@pytest.mark.parametrize("folder", ["local", "verified"])
def test_snapshot(folder):
    root = Path("outputs/properties/v5")
    path = root / folder / "properties.duckdb"
    if not path.exists():
        pytest.skip("Requires downloaded v0.5 data")
    with duckdb.connect(str(path), read_only=True) as db:
        audit(db, folder == "local")
        for row in [*nist(root), *walton(root)]:
            assert (
                db.execute(
                    """select chemical,physical,functional,chemical_read_margin,
            functional_read_margin from triplets where study_id=? and sample=?""",
                    row[:2],
                ).fetchone()
                == row[6:]
            )
        assert db.execute(
            """select chemical_delta,physical_delta,functional_delta
            from triplet_changes where study_id=? and reference_id='21' and target_id='9'""",
            [K],
        ).fetchone() == (37.9, 0.3, -15.9)
