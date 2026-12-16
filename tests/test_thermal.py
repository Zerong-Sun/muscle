import duckdb
import pytest

from properties.thermal import charge, evaluate, feature


def test_reference_rules():
    assert charge("D", 3.67) == pytest.approx(-0.5)
    assert charge("K", 10.4) == pytest.approx(0.5)
    a = feature("D", "A", 6, "rules")
    b = feature("A", "D", 6, "rules")
    assert a[-4:] == pytest.approx([-b[-4], b[-3], -b[-2], b[-1]])
    assert a[:-4] == feature("D", "A", 6, "identity")


def test_curve_respects_assay_and_exclusions():
    with duckdb.connect() as db:
        db.execute("""create table thermal as select 'train' split,i cluster_id,
         i parent_hash,'A' wt_residue,'D' mut_residue,7 ph, i dtm,
         i child_hash,'eligible' status,i pmid,i doi,'scan' method_norm,
         'a' measure_norm,'b' buffer_norm from range(15) t(i)""")
        db.execute("update thermal set split='test' where cluster_id=14")
        db.execute("insert into thermal select * from thermal where cluster_id=1")
        db.execute(
            "insert into thermal select * "
            "replace ('b' as measure_norm) from thermal where cluster_id=2"
        )
        first = evaluate(db)
        assert first["observations"] == 16
        db.execute(
            "insert into thermal select * "
            "replace ('source_overlap' as status, 999 as dtm) from thermal"
        )
        assert evaluate(db) == first
