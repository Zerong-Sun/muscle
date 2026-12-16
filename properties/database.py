"""Import a verified AlkaliProtein snapshot and optional paired assay records."""

import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal

import duckdb
from pydantic import BaseModel, ConfigDict, Field, model_validator

from . import VERSION

RELEASE = "908d2a1816761c47d1cbb30ac9e61c308cfd961b212ff63ef470f61e66923822"
RELEASE_GROUPS = Path(__file__).with_name("release_groups.json")
RESIDUAL = "enzyme_residual_activity_after_alkali"
HEAT = RESIDUAL + "_heat"
TABLES = (
    "sources",
    "tasks",
    "constructs",
    "chains",
    "exposures",
    "protocol_steps",
    "readout_protocols",
    "observations",
    "site_measurements",
    "splits",
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Record(BaseModel):
    model_config = ConfigDict(
        extra="forbid",
        allow_inf_nan=False,
        str_min_length=1,
        str_strip_whitespace=True,
        strict=True,
    )


class Features(Record):
    sequence: str = Field(pattern=r"^[ACDEFGHIKLMNPQRSTVWY]+$")
    ph: float
    temperature_c: float = Field(gt=-273.15)
    duration_h: float = Field(ge=0)
    pressure_mpa: float | None = Field(default=None, gt=0)
    md_contact_fraction: float | None = Field(default=None, ge=0, le=1)
    md_run_id: str | None = None

    @model_validator(mode="after")
    def require_md_source(self):
        if (self.md_contact_fraction is None) != (self.md_run_id is None):
            raise ValueError("An MD value requires a matching run ID and vice versa")
        return self


class Assay(Features):
    observation_id: str
    study_id: str
    source_url: str
    source_locator: str
    rights_basis: str
    group_id: str
    family_id: str
    parent_id: str
    construct_id: str
    batch_id: str | None = None
    exposure_id: str
    readout_id: str
    task_id: str
    unit: str
    denominator: str
    lower: float | None = None
    upper: float | None = None
    linkage: Literal["none", "same_sample", "documented_split"] = "none"
    sample_id: str | None = None
    linkage_ref: str | None = None
    chemical_pct: float | None = Field(default=None, ge=0, le=100)
    chemical_assay: str | None = None
    monomer_pct: float | None = Field(default=None, ge=0, le=100)
    physical_assay: str | None = None

    @model_validator(mode="after")
    def check_labels(self):
        if self.upper is None and self.lower is None:
            raise ValueError("Missing endpoint")
        if self.upper is not None and self.lower is not None and self.upper < self.lower:
            raise ValueError("Inverted bounds")
        for value, method in [
            (self.chemical_pct, self.chemical_assay),
            (self.monomer_pct, self.physical_assay),
        ]:
            if (value is None) != (method is None):
                raise ValueError("Auxiliary measurements and assay definitions must be paired")
            if value is not None and (
                self.linkage == "none" or not self.sample_id or not self.linkage_ref
            ):
                raise ValueError("Missing evidence for sample linkage")
        return self


def validate_groups(records):
    seen, identities, conditions, samples = {}, {}, {}, {}
    for r in records:
        if identities.setdefault(r.construct_id, r.sequence) != r.sequence:
            raise ValueError("Conflicting construct identity")
        condition = (r.ph, r.temperature_c, r.duration_h, r.pressure_mpa)
        if conditions.setdefault(r.exposure_id, condition) != condition:
            raise ValueError("Conflicting exposure")
        if r.sample_id:
            identity = (r.construct_id, r.batch_id, r.exposure_id)
            if samples.setdefault(r.sample_id, identity) != identity:
                raise ValueError("Conflicting sample identity")
        for field in (
            "study_id",
            "family_id",
            "parent_id",
            "sequence",
            "construct_id",
            "sample_id",
            "md_run_id",
        ):
            value = getattr(r, field)
            if value and seen.setdefault((field, value), r.group_id) != r.group_id:
                raise ValueError(f"Cross-fold leakage in {field}")


def check_file(path, info):
    if digest(path) != info["sha256"]:
        raise ValueError(f"Checksum mismatch: {path.name}")


def groups(views):
    manifest = json.loads((views / "views_manifest.json").read_text())
    path = views / "split_manifest.csv"
    check_file(path, manifest["tables"][path.name])
    result = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if (row["protocol"], row["identity_threshold_pct"], row["assignment"]) != (
                "joint_strict",
                "40",
                "test",
            ):
                continue
            oid = row["observation_id"]
            if oid in result or row["partition"] != "development":
                raise ValueError("Duplicate or non-development assignment")
            result[oid] = (row["group_id"], row["construct_id"])
    return result


def ingest(db, source, views):
    manifest = json.loads((source / "manifest.json").read_text())
    for table in TABLES:
        path = source / f"{table}.csv"
        info = manifest["tables"][table]
        check_file(path, info)
        db.execute(
            f"""CREATE TABLE {table} AS SELECT * FROM
                   read_csv(?,header=true,all_varchar=true, sample_size=-1)""",
            [str(path)],
        )
        if db.execute(f"SELECT count(*) FROM {table}").fetchone()[0] != info["rows"]:
            raise ValueError(f"Row count mismatch: {table}")
    db.execute("""CREATE VIEW evidence AS
        SELECT o.*, e.ph::DOUBLE ph, e.temperature_c::DOUBLE temperature_c,
               e.duration_h::DOUBLE duration_h, e.metadata_json exposure_metadata,
               c.sequence_status, p.protocol_json, s.partition,
               json_extract_string(o.measurement_json,'$.bridge_linkage_scope') linkage_scope
        FROM observations o JOIN exposures e USING (exposure_id)
        JOIN constructs c USING (construct_id) JOIN readout_protocols p USING (readout_id)
        JOIN splits s USING (observation_id)
        JOIN sources USING (source_id) JOIN tasks USING (task_id, domain, unit)""")
    count, unique = db.execute(
        "SELECT count(*),count(DISTINCT observation_id) FROM evidence"
    ).fetchone()
    if count != unique or count != manifest["tables"]["observations"]["rows"]:
        raise ValueError("Missing or duplicate evidence keys")
    mapping = groups(views) if views else json.loads(RELEASE_GROUPS.read_text())
    records = []
    cursor = db.execute(
        """SELECT e.*, c.sequence, c.sequence_sha256 FROM evidence e
        LEFT JOIN chains c USING (construct_id)
        WHERE partition='development' AND domain='enzyme' AND task_id IN (?,?)
        AND candidate_status='direct_full_sequence_candidate' AND evidence_role='direct'
        AND duplicate_of IS NULL ORDER BY observation_id""",
        [RESIDUAL, HEAT],
    )
    keys = [col[0] for col in cursor.description]
    for values in cursor.fetchall():
        row = dict(zip(keys, values, strict=True))
        group, construct = mapping[row["observation_id"]]
        if (
            construct != row["construct_id"]
            or row["sequence_status"] not in ("verified_complete", "verified_reconstructed")
            or not row["sequence"]
            or hashlib.sha256(row["sequence"].encode()).hexdigest() != row["sequence_sha256"]
        ):
            raise ValueError("Unverified chain identity")
        kind = row["label_kind"]
        lo, hi = row["lower"], row["upper"]
        if kind == "point":
            lo = hi = row["value"]
        elif (kind, lo is not None, hi is not None) not in {
            ("interval", True, True),
            ("right_censored", True, False),
            ("left_censored", False, True),
        }:
            raise ValueError("Inconsistent interval")
        common = {k: row[k] for k in Assay.model_fields if k in row}
        common.update(
            lower=float(lo) if lo else None,
            upper=float(hi) if hi else None,
            group_id=group,
            rights_basis=row["rights_basis"] or row["redistribution"],
        )
        records.append(Assay(**common))
    return records


def build(target: Path, source=None, views=None, extra=None, review=None):
    """Construct in isolation, then atomically replace only the requested database."""
    if target.suffix != ".duckdb" or (not source and not extra):
        raise ValueError("Specify an input and a .duckdb output")
    if source and digest(source / "manifest.json") == RELEASE:
        views = None
    elif source and not views:
        raise ValueError("Local snapshots require verified views")
    target.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=target.parent) as tmp:
        path = Path(tmp) / "properties.duckdb"
        with duckdb.connect(str(path)) as db:
            records = ingest(db, source, views) if source else []
            if source:
                from .expansion import load

                load(db, review)
            if extra:
                records.extend(
                    Assay.model_validate_json(line)
                    for line in extra.read_text().splitlines()
                    if line.strip()
                )
            if not records:
                raise ValueError("No training records")
            validate_groups(records)
            db.execute("""CREATE TABLE provenance(version VARCHAR, snapshot_sha256 VARCHAR,
                splits_sha256 VARCHAR, extra_sha256 VARCHAR)""")
            db.execute(
                "INSERT INTO provenance VALUES (?,?,?,?)",
                [
                    VERSION,
                    digest(source / "manifest.json") if source else None,
                    digest(views / "split_manifest.csv" if views else RELEASE_GROUPS)
                    if source
                    else None,
                    digest(extra) if extra else None,
                ],
            )
            fields = Assay.model_fields
            cols = [
                f'"{k}" ' + ("DOUBLE" if v.annotation in (float, float | None) else "VARCHAR")
                for k, v in fields.items()
            ]
            db.execute("CREATE TABLE assays (" + ",".join(cols) + ", PRIMARY KEY(observation_id))")
            db.executemany(
                "INSERT INTO assays VALUES (" + ",".join("?" for _ in fields) + ")",
                [list(r.model_dump().values()) for r in records],
            )
            db.execute("""CREATE VIEW coverage AS SELECT task_id, unit, denominator,
                count(*) n, count(DISTINCT group_id) groups_n, count(chemical_pct) chemical_n,
                count(monomer_pct) monomer_n, count(md_contact_fraction) md_n
                FROM assays GROUP BY ALL""")
        path.replace(target)
