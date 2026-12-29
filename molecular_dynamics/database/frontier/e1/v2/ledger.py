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
