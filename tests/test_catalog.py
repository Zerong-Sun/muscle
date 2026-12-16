import duckdb
import pytest

from properties import catalog


def test_controls_and_distribution(monkeypatch, tmp_path):
    def rows(path, index):
        assert path.name == "12472202.xml"
        return [[], ["ref", "Control", "1 ± 0.2", "99"], ["Day 1", "3", "97"]]

    monkeypatch.setattr(catalog, "table", rows)
    with duckdb.connect() as db:
        catalog.panels(db, tmp_path, False)
        assert db.execute("""select count(*), count(temperature_c),count(spread)
            from literature_readouts""").fetchone() == (12, 8, 2)
        assert db.table("paired_conditions").fetchall() == []


def test_conflicting_control(monkeypatch, tmp_path):
    monkeypatch.setattr(catalog, "table", lambda path, i: [[], ["ref", "Control", str(i), "99"]])
    with duckdb.connect() as db, pytest.raises(ValueError, match="Non-identical"):
        catalog.panels(db, tmp_path, False)


@pytest.mark.parametrize("conflict", [False, True])
def test_cross_endpoint_checks(monkeypatch, tmp_path, conflict):
    with duckdb.connect() as db:
        files = {}
        for endpoint in ["tm", "dg", "ddg"]:
            name = f"mutation_{endpoint}/test.parquet"
            files[name] = ""
            (tmp_path / name).parent.mkdir()
            db.execute(
                f"""copy (select 'ABC' as sequence, 2 as "position",'D' mut_residue,
            'B' wt_residue,'test' split,'1' cluster_id, 'ProTherm' source_dataset,
            ph, NULL::double exp_temperature, '1' pmid,'doi' doi,1 as {endpoint},
            'b' buffer_norm,'' buffer_conc_raw,'' ion_raw,'' ion_conc_raw,'m' method_norm,
            'v' measure_norm,'' state from (values (5),(6)) t(ph)) to ? (format parquet)""",
                [str(tmp_path / name)],
            )
        monkeypatch.setattr(catalog, "SOURCES", files)
        db.execute("create table catalog_counts(e varchar,d varchar,n int,p int,t int,s int)")
        db.execute(
            "create table thermal(parent_hash varchar,child_hash varchar,"
            "pmid varchar,doi varchar,split varchar)"
        )
        if conflict:
            db.execute("insert into thermal values (NULL,NULL,NULL,'DOI','train')")
        catalog.stability(db, tmp_path)
        expected = [] if conflict else [("tm", 2)]
        assert db.execute("select endpoint,ph_count from multi_ph").fetchall() == expected
        assert db.execute(
            "select count(*) from stability where review_status='conditions'"
        ).fetchone() == (4,)
        assert db.execute(
            "select distinct review_status from stability where endpoint='tm'"
        ).fetchall() == [("split_conflict" if conflict else "context_complete",)]
