"""A2 importer invariants. No B2 workspace or simulation engine needed."""

import numpy as np
import pytest

from molecular_dynamics.database.frontier.a2.v1 import ingest


def branch():
    identity = dict(
        domain="test",
        root_id="test",
        parent_structure="test",
        chain="0",
        sequence_hash="example",
        sequence="DEMO",
        residue_map=["a", "b", "c", "d"],
        temperature_K=320,
        solvent="OBC2",
        force_field="ff14SB",
        valid_structure=True,
    )
    prep = dict(
        identity,
        kind="preparation",
        record_id="internal/test/prep",
        source="internal",
        split="regression",
        family="family",
        topology="topology",
    )
    rid = "b2/v1/test/22001/mixed/2"
    row = dict.fromkeys(ingest.records.SCHEMA.names)
    row.update(
        identity,
        pool="mixed",
        seed=22001,
        id=2,
        kind="segment",
        record_id=rid + "/md",
        run_id=rid,
        parent_id=rid,
        source="b2",
        version="v1",
        split="development",
        visibility="development",
        temperature_role="target",
        temperature_missing=False,
        ph_missing=True,
        ligand_missing=True,
        assembly_missing=True,
        coordinate_unit="nm",
        representation="CA",
        all_atoms=False,
        recomputed=False,
        valid_population=False,
        valid_time=False,
        valid_force=False,
        valid_contacts=False,
        proposal_probability_known=False,
        data_path="test_22001_mixed/md_02.npz",
        run_log="paths.csv",
        offset=0,
        frames=5,
        steps=100,
        protocol="short_md",
        bias="selected_start",
        integrator="LangevinMiddle",
        continuous=True,
        frame_axis="step",
        time_unit="ps",
        frame_steps=[20, 40, 60, 80, 100],
        timestep_ps=0.002,
        save_interval_ps=0.04,
        segment_start_ps=0.04,
        segment_end_ps=0.2,
        precision="single",
        failure_count=0,
        wall_s=1.0,
        cpu_core_s=0.5,
        array_key="ca_xyz",
    )
    return row, prep


@pytest.mark.parametrize(
    ("field", "bad"),
    [
        ("parent_id", "unknown"),
        ("source", "internal"),
        ("sequence_hash", "changed"),
        ("split", "test"),
        ("parent_structure", "other"),
        ("topology", "other"),
        ("temperature_K", 300),
        ("ph", 7),
        ("ph_missing", False),
        ("condition_id", "automatic"),
        ("coordinate_unit", "Å"),
        ("data_path", "../other.npz"),
        ("frame_steps", [20, 40, 80, 60, 100]),
        ("transition_time_ps", 0.0),
        ("time_unit", "ns"),
        ("valid_time", True),
        ("valid_population", True),
        ("valid_force", True),
        ("bias", "unbiased"),
    ],
)
def test_reject_bad_handoff(field, bad):
    row, prep = branch()
    ingest._check(row, prep, False, 100)
    with pytest.raises(ValueError):
        ingest._check(dict(row, **{field: bad}), prep, False, 100)


def test_proposal_has_no_clock():
    row, prep = branch()
    row.update(
        kind="candidate",
        record_id=row["parent_id"],
        parent_id=prep["record_id"],
        run_id="b2/v1/test/22001/mixed",
        data_path="test_22001_mixed/pool.npz",
        run_log="candidates.csv",
        offset=2,
        frames=1,
        protocol="geometric_proposal",
        bias="proposal",
        integrator=None,
        continuous=False,
        frame_axis=None,
        time_unit=None,
        frame_steps=[],
        timestep_ps=None,
        save_interval_ps=None,
        segment_start_ps=None,
        segment_end_ps=None,
        wall_s=None,
        cpu_core_s=None,
        precision=None,
        failure_count=None,
    )
    ingest._check(row, prep, True)
    with pytest.raises(ValueError):
        ingest._check(dict(row, segment_start_ps=0.0), prep, True)


def test_check_coordinate_index(tmp_path):
    file = tmp_path / "frames.npz"
    x = np.arange(36.0).reshape(3, 4, 3)
    ca = np.array([1, 2])
    np.savez(file, ca_xyz=x[:, ca], xyz=x)
    np.testing.assert_array_equal(ingest._coordinates(file, ca, 3), x[:, ca])
    with pytest.raises(ValueError, match="index"):
        ingest._coordinates(file, ca[::-1], 3)
    with pytest.raises(ValueError, match="layout"):
        ingest._coordinates(file, ca, 2)
