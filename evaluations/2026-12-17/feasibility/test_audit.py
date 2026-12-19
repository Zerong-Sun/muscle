"""Synthetic isolation tests. No private snapshot required."""

import importlib.util
from pathlib import Path

import duckdb
import numpy as np
import pytest

spec = importlib.util.spec_from_file_location("dry_audit", Path(__file__).with_name("audit.py"))
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


def test_panels_skip_unknown_and_unmatched_or_missing_concentration():
    with duckdb.connect() as db:
        db.execute("""
            create table stability as
            select 'train' as split, 'c' cluster_id, 'p' parent_hash, 'paper' pmid,
              'scan' method_norm, 'DSC' measure_norm, b buffer_norm,
              null exp_temperature, child child_hash, ph, 'A' wt_residue, 'L' mut_residue,
              pos as position, case when child='v3' then null else '50 mM' end buffer_conc_raw,
              null ion_raw, null ion_conc_raw, null state, 'tm' endpoint,
              'context_complete' review_status
            from (values ('v1',1),('v2',2),('v3',3)) v(child,pos)
            cross join (values (4), (8), (8)) t(ph)
            cross join (values ('named'),('Unknown')) a(b)
        """)
        counts = audit.panel_inventory(db)
        assert counts["category_across_7"]["all"]["rectangles"] == 3
        assert counts["recorded_context_all_ph"]["train"]["same_substitution"] == 1
        assert counts["buffer_concentration_all_ph"]["all"]["panels"] == 1
        db.execute("delete from stability where child_hash='v1' and ph=4")
        assert audit.panel_inventory(db)["buffer_concentration_all_ph"]["all"]["rectangles"] == 0


@pytest.mark.parametrize("control", [True, False])
def test_unseen_chemistry_and_function_are_never_used(control):
    rng = np.random.default_rng(7)
    x, y = rng.normal(size=(32, 9)), rng.normal(size=32)
    blocks = np.repeat(np.arange(4), 8)
    held = blocks == 1
    before = audit.transfer(x, y, blocks, ~held, held, self_control=control)
    x[held, 7:] = np.nan
    y[held] = np.nan
    after = audit.transfer(x, y, blocks, ~held, held, self_control=control)
    assert np.isfinite(before).all()
    np.testing.assert_array_equal(before, after)
