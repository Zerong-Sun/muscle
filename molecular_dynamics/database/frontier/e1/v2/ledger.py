"""Count each process once, including discarded trials and independent validation."""

import json
from zipfile import ZipFile

import replay as r
from seal import PHYSICS, PRODUCTION


def read(path):
    return list(map(json.loads, path.read_text().splitlines()))


def zipped(path):
    with ZipFile(path / "raw.zip") as z:
        return r.lines(z, "process.jsonl")


def ledger(table):
    def record(stage, work, rows, scope="exclusive", reject=False):
        assert len(rows) > 0 and all(item["wall_s"] > 0 for item in rows)
        assert all(item["rc"] == 0 for item in rows)
        table["campaign"].append(
            dict(
                stage=stage,
                task=work,
                scope=scope,
                processes=len(rows),
                excluded=len(rows) if reject else 0,
                process_s=sum(v["wall_s"] for v in rows),
                cpu_s=sum(v["cpu_s"] for v in rows) if all("cpu_s" in v for v in rows) else "",
            )
        )

    record("J01", "smoke", read(r.RAW / "J01/process.jsonl"), "shared")
    for stage in (*PRODUCTION, *PHYSICS, "K03", "K04"):
        record(
            stage, "dynamics", zipped(r.RAW / stage), "physics" if stage in PHYSICS else "exclusive"
        )
    for stage in ("Y01", "Y02"):
        record(
            stage,
            "sync",
            read(r.ROOT / "sync" / r.RAW.relative_to(r.ROOT) / stage / "process.jsonl"),
            "shared" if stage == "Y01" else "exclusive",
        )
    for stage in ("N02a", "N02"):
        record(
            stage,
            "lists",
            zipped(r.ROOT / "neighbor" / r.RAW.relative_to(r.ROOT) / stage),
            reject=stage == "N02a",
        )
    for phase in ("accuracy", "tune", "confirm", "holdout"):
        record(
            "K02",
            phase,
            read(r.ROOT / "sweep" / r.RAW.relative_to(r.ROOT) / "K02" / (phase + ".jsonl")),
            "shared" if phase == "accuracy" else "exclusive",
        )
    for stage in ("A01", "A02"):
        record(stage, "validation", read(r.RAW / stage / "process.jsonl"), "CPU")
    supplementary(table)
    reconcile_holds(table)


def supplementary(table):
    """Separately measured operations do not represent whole child processes."""
    import csv

    rel = r.RAW.relative_to(r.ROOT)
    stats = read(r.ROOT / "stats" / rel / "T01/stats.jsonl")
    with (r.ROOT / "neighbor" / rel / "N02/references.csv").open() as f:
        costs = list(csv.DictReader(f))
    assert len(stats) == 7 and len(costs) == 6
    for stage, part, key, records in (
        ("T01", "create", "setup_s", stats[:1]),
        ("T01", "contact", "wall_s", stats[1:]),
        ("N02", "prepare", "prep_wall_s", costs),
        ("N02", "reference", "recheck_wall_s", costs),
    ):
        table["ancillary"].append(
            dict(
                stage=stage,
                component=part,
                calls=len(records),
                measured_s=sum(float(d[key]) for d in records),
            )
        )


def reconcile_holds(table):
    """Compare the dispatch log with the actual AGX capture times, including the failed probe."""
    import csv
    from datetime import datetime

    with (r.RAW / "dispatch.csv").open() as f:
        records = list(csv.DictReader(f))

    def when(s):
        # Manual dispatch records have second precision. Use the same precision on both sides.
        return datetime.fromisoformat(s).replace(microsecond=0)

    def events(event):
        return [when(v["local_time_utc_plus_8"] + "+08:00") for v in records if v["event"] == event]

    windows = list(zip(events("render_hold"), events("render_resumed"), strict=True))
    assert all(a < b for a, b in windows)
    assert events("renderer_running")[-1] >= windows[-1][1]
    assert events("dispatch_running")[-1] >= events("dispatch_resumed")[-1]
    failed = read(r.RAW / "exclusive/N02a.jsonl")
    assert failed[-1]["rc"] != 0 and not failed[-1]["overlap"]
    trial = dict(stage="N02a", start=failed[0]["time"], end=failed[-1]["time"])
    for row in [*table["exclusivity"], trial]:
        start, end = when(row["start"]), when(row["end"])
        assert events("job_exit")[-1] <= start < end <= events("dispatch_resumed")[-1]
        assert sum(a <= start and end <= b for a, b in windows) == 1
