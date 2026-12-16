"""Release fixtures consist of measured or source-reported analytical data."""

import duckdb
import pytest

from properties.expansion import K, load


def fixture(db):
    db.execute("create table evidence(source_id varchar,study_id varchar,source_url varchar)")


def test_reviewed_panel():
    with duckdb.connect() as db:
        fixture(db)
        load(db)
        assert db.execute("""select count(*),count(distinct observation_id),
            count(distinct study_id), count(*) filter(rights_basis='local_only'),
            count(*) filter(domain='chemical') from analytical""").fetchone() == (
            4837,
            4837,
            4,
            0,
            4624,
        )
        assert db.execute("select count(*) from analytical_groups").fetchone() == (83,)
        assert db.execute("""select count(*) from analytical_groups
            where chemical_n=72 and physical_n=2 and functional_n=1""").fetchone() == (64,)
        assert db.execute("""select spr_pct,hmw_pct,lmw_pct,lc_n30_pct
            from linked_runs where group_key='35'""").fetchone() == (60.3, 1.1, 0.1, 95.9)
        assert db.execute("select spr_pct from linked_runs where group_key='20'").fetchone() == (
            106.6,
        )
        assert db.execute("""select temperature_c,magnitude,unit from analytical
            where quality='check_table'""").fetchall() == [(15.0, 357.3, "MPa")]
        assert db.execute("""select count(*) from analytical where quality='digitized'
            and magnitude between (details_json->>'lower')::double
            and (details_json->>'upper')::double""").fetchone() == (9,)


def test_overlapping_source_refused():
    with duckdb.connect() as db:
        fixture(db)
        db.execute("insert into evidence values (?,?,?)", ["alias", "old", "https://doi.org/" + K])
        with pytest.raises(ValueError, match="Overlapping"):
            load(db)
