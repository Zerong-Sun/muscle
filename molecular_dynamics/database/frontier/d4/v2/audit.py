"""Only anonymous counts are exported. Use an existing, read-only v11 snapshot."""

import sys
from pathlib import Path

import duckdb

from study import digest, record


def audit(path):
    with duckdb.connect(str(path), read_only=True) as conn:
        cohort = conn.execute("""select count(*) assays, count(distinct sequence) sequence_n,
          count(distinct group_id) groups_n, count(md_contact_fraction) contacts,
          count(md_run_id) runs, count(*) filter (where md_contact_fraction is not null
          and md_run_id is not null) paired from assays""")
        stats = dict(
            zip([r[0] for r in cohort.description], cohort.fetchone(), strict=True)
        )
        states = dict(
            conn.execute(
                "select status,count(*) from v11_md_observations group by status"
            ).fetchall()
        )
    return dict(sha256=digest(path), assays=stats, observations=states)


if __name__ == "__main__":
    record(Path(sys.argv[2]), audit(Path(sys.argv[1])))
