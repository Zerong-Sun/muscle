"""Reconcile archived evidence. The exported index excludes labels and biological sequences."""

import argparse
import csv
import hashlib
import json
import math
import re
import sqlite3
import tempfile
from collections import Counter, defaultdict
from contextlib import closing
from dataclasses import dataclass, replace
from itertools import combinations
from pathlib import Path

import audit_external_scope as external
import pyarrow.parquet as pq
from audit_legacy_evidence import TRAINING, reconcile

MAIN = "local-v0.6.2-sequence-review"
PUBLIC = "release-v0.6.2"
EXTERNAL = "aggregation-review-2026-12-13/hf-reference/external_validation/2026-12-09"
APP_ID = 0x414C4B49
DIRECT = "direct_full_sequence_candidate"


def _hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _key(kind, *values):
    # Domain-separated pseudonyms support equality checks without publishing raw keys.
    payload = json.dumps([kind, *values], separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(payload.encode()).hexdigest()


def _unique(rows, field):
    result = {r[field]: r for r in rows}
    if not all(result) or len(result) != len(rows):
        raise ValueError(f"Ambiguous {field}")
    return result


def _table(directory, manifest, filename):
    path = directory / filename
    spec = manifest["tables"][path.stem if path.stem in manifest["tables"] else filename]
    if _hash(path) != spec["sha256"]:
        raise ValueError(f"Incorrect hash for {filename}")
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream, strict=True))
    if len(rows) != spec["rows"]:
        raise ValueError(f"Incorrect count for {filename}")
    return rows


def _bounds(row):
    # Digitization ranges are not sampling confidence intervals.
    if row.get("reading_min") or row.get("reading_max"):
        low, high = float(row["reading_min"]), float(row["reading_max"])
        if row["unit"] != row["reading_unit"] or not low <= float(row["value"]) <= high:
            raise ValueError("Inconsistent digitization range")
    elif row["value"] != "":
        low = high = float(row["value"])
    elif row["lower"] or row["upper"]:
        low = float(row["lower"] or "-inf")
        high = float(row["upper"] or "inf")
    else:
        return None
    if (
        low > high
        or math.isnan(low)
        or math.isnan(high)
        or not (math.isfinite(low) or math.isfinite(high))
    ):
        raise ValueError("Invalid numeric evidence")
    return low, high


def _year_sources(outputs, hashes):
    directory = outputs / "alkali-db-v0.1/curated"
    years = {}
    digests = []
    for path in sorted(directory.glob("*.json")):
        digests.append(_hash(path))
        source = json.loads(path.read_text())["source"]
        k = source["family"], source["url"].split("#")[0]
        year = int(source["year"])
        if years.setdefault(k, year) != year:
            raise ValueError("Conflicting source years")
    hashes["legacy_source_bundle"] = _key("file_hashes", digests)
    return years


@dataclass(frozen=True)
class Entry:
    oid: str
    source: str
    study: str
    related: str
    construct: str
    parent: str
    chains: tuple
    status: str
    endpoint: str
    protocol: str
    condition: str
    bounds: tuple | None
    eligible: bool
    year: int | None
    dose: bool
    duration: bool
    temperature: bool
    denominator: bool
    duplicate: str = ""


def _snapshot(directory, years, hashes, name):
    path = directory / "manifest.json"
    hashes[name] = _hash(path)
    manifest = json.loads(path.read_text())

    def table(base):
        return _table(directory, manifest, base + ".csv")

    observations = _unique(table("observations"), "observation_id")
    by_local = _unique(list(observations.values()), "local_id")
    exposures = _unique(table("exposures"), "exposure_id")
    readouts = _unique(table("readout_protocols"), "readout_id")
    groups = _unique(table("splits"), "observation_id")
    constructs = _unique(table("constructs"), "construct_id")
    chains = defaultdict(set)
    for r in table("chains"):
        if hashlib.sha256(r["sequence"].encode("ascii")).hexdigest() != r["sequence_sha256"]:
            raise ValueError("Archive chain checksum mismatch")
        chains[r["construct_id"]].add(r["sequence_sha256"])

    result = {}
    for oid, row in observations.items():
        ex = exposures[row["exposure_id"]]
        cid, sid = row["construct_id"], row["study_id"]
        if groups[oid]["partition"] != "development":
            raise ValueError("Unexpected historical partition")
        duplicate = by_local[row["duplicate_of"]]["observation_id"] if row["duplicate_of"] else ""
        if duplicate == oid or (duplicate and observations[duplicate]["duplicate_of"]):
            raise ValueError("Cyclic or unresolved duplicate chain")
        protocol = _key(
            "protocol",
            sid,
            row["task_id"],
            row["unit"],
            row["denominator"],
            readouts[row["readout_id"]]["protocol_json"],
        )
        result[oid] = Entry(
            oid,
            row["source_id"],
            sid,
            groups[oid]["evidence_group"],
            cid,
            row["parent_id"],
            tuple(sorted(chains[cid])),
            constructs[cid]["sequence_status"],
            row["task_id"],
            protocol,
            _key("condition", protocol, ex),
            _bounds(row),
            row["candidate_status"] == DIRECT,
            years.get((sid, row["source_url"].split("#")[0])),
            bool(ex["ph"] or ex["alkali_molar"]),
            bool(ex["duration_h"]),
            bool(ex["temperature_c"]),
            bool(row["denominator"]),
            duplicate,
        )
    return result, observations, exposures


def _legacy(outputs, local, raw, exposures, hashes):
    path = outputs / TRAINING
    hashes["legacy"] = _hash(path)
    fields = [
        "measurement_id",
        "source_family",
        "endpoint",
        "label_type",
        "label_value",
        "sequence_sha256",
        "naoh_m",
        "exposure_h",
        "temperature_c",
        "cycles",
    ]
    rows = pq.read_table(path, columns=fields).to_pylist()
    matched = reconcile(rows, list(raw.values()))
    result = {}
    for r in rows:
        current = matched[r["measurement_id"]]
        base = local[current["observation_id"]]
        ex = exposures[current["exposure_id"]]
        for old, new in (
            ("naoh_m", "alkali_molar"),
            ("exposure_h", "duration_h"),
            ("temperature_c", "temperature_c"),
            ("cycles", "cycles"),
        ):
            if r[old] != (float(ex[new]) if ex[new] else None):
                raise ValueError("Legacy exposure mismatch")
        fingerprint = r["sequence_sha256"]
        if not re.fullmatch("[0-9a-f]{64}", fingerprint) or (
            base.chains and base.chains != (fingerprint,)
        ):
            raise ValueError("Legacy chain mismatch")
        result[base.oid] = replace(
            base, chains=(fingerprint,), status="legacy_only" if not base.chains else base.status
        )
    return result


def _external(directory, hashes):
    data = external._read_inputs(directory)
    hashes["external"] = external.MANIFEST_SHA256
    rows = external._table(data[external.MAIN])
    subset = external._table(data[external.FROZEN])
    if subset != {k: r for k, r in rows.items() if r["model_task"] == external.ENZYME}:
        raise ValueError("Enzyme archive differs from its enclosing panel")
    entries = {}
    for oid, row in rows.items():
        if row["cohort"] != "retrospective_external_measurement" or not row["related_study_group"]:
            raise ValueError("Unclassified external evidence")
        year = re.search(r"(?:19|20)\d{2}$", row["study"])
        protocol = _key(
            "protocol",
            row["study_group"],
            row["endpoint"],
            row["unit"],
            row["denominator"],
            row["assay"],
        )
        condition = _key(
            "condition",
            protocol,
            row["condition_group"],
            row["duration_h"],
            *(row[k] for k in external.EXPOSURE),
        )
        entries[oid] = Entry(
            oid,
            row["source_id"],
            row["study_group"],
            row["related_study_group"],
            row["construct"],
            "",
            (row["sequence_sha256"],),
            row["sequence_evidence_tier"],
            row["endpoint"],
            protocol,
            condition,
            _bounds(row),
            False,
            int(year.group()) if year else None,
            bool(row["pH"] or row["NaOH_M"]),
            bool(row["duration_h"]),
            bool(row["temperature_C"]),
            bool(row["denominator"]),
        )
    return entries, {k: entries[k] for k in subset}, rows


def _supplemental(outputs, hashes):
    path = outputs / "alkali-mac-training/ephod-training/data/training.sqlite"
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        data = db.execute("""
            SELECT native_record_json FROM supplemental_reference_evidence ORDER BY record_id
        """).fetchall()
    hashes["supplemental_records"] = _key("supplemental_records", data)
    return [json.loads(x[0]) for x in data]


def _summary(entries):
    rows = list(entries.values())
    return {
        "observations": len(rows),
        "studies": len({r.study for r in rows}),
        "sources": len({r.source for r in rows}),
        "related_groups": len({r.related for r in rows if r.related}),
        "distinct_chain_fingerprints": len({s for r in rows for s in r.chains}),
        "distinct_chain_sets": len({r.chains for r in rows if r.chains}),
        "endpoints": len({r.endpoint for r in rows}),
        "protocols": len({r.protocol for r in rows}),
        "exposure_protocols": len({r.condition for r in rows}),
        "missing_chain": sum(not r.chains for r in rows),
        "missing_duration": sum(not r.duration for r in rows),
        "missing_numeric_temperature": sum(not r.temperature for r in rows),
        "missing_ph_and_molar": sum(not r.dose for r in rows),
        "missing_denominator": sum(not r.denominator for r in rows),
        "missing_source_year": sum(r.year is None for r in rows),
        "eligible_in_snapshot": sum(r.eligible for r in rows),
        "full_numeric_exposure": sum(r.dose and r.duration and r.temperature for r in rows),
    }


def _compare(local, public, legacy, ext, raw, released):
    if not public.keys() <= local.keys() or local.keys() & ext.keys():
        raise ValueError("Unexpected observation ID overlap")
    for oid, b in public.items():
        a = local[oid]
        if (
            any(
                raw[oid][k] != released[oid][k]
                for k in raw[oid]
                if k not in {"construct_id", "redistribution", "rights_basis"}
            )
            or a.condition != b.condition
            or (b.chains and a.chains != b.chains)
        ):
            raise ValueError("Nonidentical public evidence")
    duplicates = [(r, local[r.duplicate]) for r in local.values() if r.duplicate]
    return {
        "public_in_local": len(public),
        "public_construct_key_changed": sum(
            local[k].construct != r.construct for k, r in public.items()
        ),
        "public_preexisting_chains_verified": sum(bool(r.chains) for r in public.values()),
        "public_newly_linked_chain": sum(
            bool(local[k].chains) and not r.chains for k, r in public.items()
        ),
        "legacy_in_local": len(legacy),
        "legacy_with_matching_current_chain": sum(bool(local[k].chains) for k in legacy),
        "legacy_chains_only_in_legacy": sum(not local[k].chains for k in legacy),
        "legacy_in_public": len(legacy.keys() & public.keys()),
        "explicit_duplicate_links": len(duplicates),
        "duplicate_different_numeric_bounds": sum(x.bounds != y.bounds for x, y in duplicates),
        "duplicate_different_exposure_or_readout_id": sum(
            any(raw[x.oid][k] != raw[y.oid][k] for k in ("exposure_id", "readout_id"))
            for x, y in duplicates
        ),
        "duplicate_different_protocol_or_exposure": sum(
            x.condition != y.condition for x, y in duplicates
        ),
        "duplicate_different_denominator": sum(
            raw[x.oid]["denominator"] != raw[y.oid]["denominator"] for x, y in duplicates
        ),
        "distinct_observation_ids": len(local) + len(ext),
    }


def _supplement_matches(r, ref):
    if r["study_group"].casefold() != ref.get("study_id", "").casefold():
        return False
    if (
        r["endpoint"].lower().replace(" ", "_") != ref["endpoint"]
        or r["unit"] != ref["unit"]
        or not r["value"]
        or not ref.get("value")
    ):
        return False
    if not r["temperature_reported"].startswith("["):
        return False
    temps = json.loads(r["temperature_reported"])
    return temps == [float(ref[k]) for k in ("incubation_c_lower", "incubation_c_upper")] and all(
        float(r[a]) == float(ref[b])
        for a, b in (("pH", "exposure_ph"), ("duration_h", "exposure_hours"), ("value", "value"))
    )


def _isolation(local, legacy, ext, raw_ext, refs):
    main_sources = {k.casefold() for r in local.values() for k in (r.study, r.source)}
    main_chains = {s for r in local.values() for s in r.chains}
    old_chains = {s for r in legacy.values() for s in r.chains}
    ref_sources = {r["study_id"].casefold() for r in refs if r.get("study_id")}
    ref_chains = {r.get("reference_sequence_sha256") for r in refs}
    flags = {}
    for k, r in ext.items():
        sources = {r.study.casefold(), r.source.casefold()}
        chain = r.chains[0]
        flags[k] = {
            "main_source": bool(sources & main_sources),
            "main_chain": chain in main_chains,
            "legacy_chain": chain in old_chains,
            "supplemental_study": bool(sources & ref_sources),
            "supplemental_chain": chain in ref_chains,
            "supplemental_measurement_match": any(
                _supplement_matches(raw_ext[k], ref) for ref in refs
            ),
        }
    # Propagate across the entire connected component of study, group and chain links.
    blocked = {k for k, f in flags.items() if any(f.values())}
    while True:
        links = {
            (field, getattr(ext[k], field))
            for k in blocked
            for field in ("study", "related", "chains")
        }
        more = {
            k
            for k, r in ext.items()
            if any((f, getattr(r, f)) in links for f in ("study", "related", "chains"))
        }
        if more <= blocked:
            break
        blocked.update(more)
    for k, f in flags.items():
        f["linked_to_prior_evidence"] = k in blocked
    summary = {name: sum(f[name] for f in flags.values()) for name in next(iter(flags.values()))}
    summary.update(
        after_measurement_exclusion=sum(
            not f["supplemental_measurement_match"] for f in flags.values()
        ),
        supplemental_screened=len(refs),
        supplemental_without_study=sum(not r.get("study_id") for r in refs),
        supplemental_without_chain=sum(not r.get("reference_sequence_sha256") for r in refs),
        after_group_exclusion=_summary({k: r for k, r in ext.items() if k not in blocked}),
        prospective_rows=0,
    )
    return summary, flags


def _pairs(entries):
    buckets = defaultdict(lambda: defaultdict(list))
    for r in entries.values():
        if r.chains and r.denominator and r.bounds is not None and not r.duplicate:
            buckets[r.condition][r.chains].append(r)
    eligible = []
    for bucket in buckets.values():
        singleton = [v[0] for v in bucket.values() if len(v) == 1]
        eligible.extend(combinations(singleton, 2))
    resolved = [
        (a, b) for a, b in eligible if a.bounds[1] < b.bounds[0] or b.bounds[1] < a.bounds[0]
    ]
    return {
        "pairs": len(eligible),
        "resolved": len(resolved),
        "resolved_chain_pairs": len({frozenset((a.chains, b.chains)) for a, b in resolved}),
        "resolved_studies": len({a.study for a, _ in resolved}),
        "resolved_groups": len({a.related for a, _ in resolved}),
        "resolved_conditions": len({a.condition for a, _ in resolved}),
        "resolved_with_common_parent": sum(
            bool(a.parent) and a.parent == b.parent for a, b in resolved
        ),
        "resolved_with_numeric_exposure": sum(
            all(r.dose and r.duration and r.temperature for r in pair) for pair in resolved
        ),
    }


def _audit(outputs):
    hashes = {}
    years = _year_sources(outputs, hashes)
    root = outputs / "alkaliprotein"
    local, raw, ex = _snapshot(root / MAIN, years, hashes, "local")
    public, released, _ = _snapshot(root / PUBLIC, years, hashes, "public")
    legacy = _legacy(outputs, local, raw, ex, hashes)
    ext, subset, raw_ext = _external(root / EXTERNAL, hashes)
    cohorts = dict(local=local, public=public, legacy=legacy, external=ext, external_enzyme=subset)
    if [len(c) for c in cohorts.values()] != [3942, 3522, 245, 64, 7]:
        raise ValueError("Unexpected archived populations")
    overlap = _compare(local, public, legacy, ext, raw, released)
    overlap["enzyme_subset_in_external"] = len(subset)
    refs = _supplemental(outputs, hashes)
    isolation, flags = _isolation(local, legacy, ext, raw_ext, refs)
    isolation["linked_enzyme_subset"] = sum(flags[k]["linked_to_prior_evidence"] for k in subset)
    candidate = {k: r for k, r in local.items() if r.eligible}
    archives = {name: _summary(table) for name, table in cohorts.items()}
    archives["eligible"] = _summary(candidate)
    pairs = {"eligible": _pairs(candidate), "legacy": _pairs(legacy), "external": _pairs(ext)}
    for endpoint in (external.ENZYME, "enzyme_residual_activity_after_alkali_heat", "column_dbc10"):
        pairs[endpoint] = _pairs({k: r for k, r in candidate.items() if r.endpoint == endpoint})
    report = {
        "archives": archives,
        "sha256": hashes,
        "overlap": overlap,
        "independence": isolation,
        "pairs": pairs,
        "time_provenance": {
            "source_year_counts": {
                name: dict(sorted(Counter(str(r.year) for r in t.values() if r.year).items()))
                for name, t in cohorts.items()
            },
            "verified_prelabel_predictions": 0,
            "basis": "Explicit curated source family plus URL, or external study citation year. "
            "No assay date or prediction lock inferred from a publication or file date.",
        },
        "scope": {
            "groups": "Local/public split evidence groups and external related-study groups "
            "are distinct conventions. Exact overlap screening cannot establish homology "
            "or independence. Legacy uses its current record links and historical hashes.",
            "pairs": "Distinct singleton chain sets in a study, endpoint, unit, denominator, "
            "assay and recorded exposure. Resolution requires disjoint intervals. "
            "No shared lineage or full exposure assumed. Pairs are dependent.",
            "duplicates": "Flags retain conflicts. No automatic pooling or deletion.",
        },
    }
    return report, cohorts, flags


def run_audit(outputs: Path) -> dict:
    return _audit(outputs)[0]


def _index(db, cohorts, flags, report):
    db.executescript(f"""
        PRAGMA application_id={APP_ID};
        CREATE TABLE evidence (
            archive TEXT, record_key TEXT, source_key TEXT, study_key TEXT, related_key TEXT,
            construct_key TEXT, parent_key TEXT, chain_set_key TEXT, chain_status TEXT,
            endpoint_key TEXT, protocol_key TEXT, condition_key TEXT, source_year INTEGER,
            missing_dose INTEGER, missing_duration INTEGER, missing_temperature INTEGER,
            missing_denominator INTEGER, current_eligible INTEGER, duplicate_key TEXT,
            PRIMARY KEY(archive,record_key)
        ) WITHOUT ROWID;
        CREATE INDEX record_links ON evidence(record_key);
        CREATE INDEX protocol_links ON evidence(condition_key);
        CREATE INDEX study_links ON evidence(study_key);
        CREATE INDEX chain_links ON evidence(chain_set_key);
        CREATE TABLE external_checks (
            record_key TEXT PRIMARY KEY, main_source INTEGER, main_chain INTEGER,
            legacy_chain INTEGER, supplemental_study INTEGER, supplemental_chain INTEGER,
            supplemental_measurement_match INTEGER, linked_to_prior_evidence INTEGER
        ) WITHOUT ROWID;
        CREATE TABLE summary (section TEXT PRIMARY KEY, content_json TEXT) WITHOUT ROWID;
    """)
    for name, rows in cohorts.items():
        db.executemany(
            "INSERT INTO evidence VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
            (
                (
                    name,
                    _key("record", k),
                    _key("source", r.source.casefold()),
                    _key("study", r.study.casefold()),
                    _key(
                        "related",
                        "external"
                        if name.startswith("external")
                        else "public"
                        if name == "public"
                        else "local",
                        r.related,
                    ),
                    _key("construct", r.construct),
                    _key("parent", r.parent) if r.parent else None,
                    _key("chain_set", r.chains) if r.chains else None,
                    r.status,
                    _key("endpoint", r.endpoint),
                    r.protocol,
                    r.condition,
                    r.year,
                    not r.dose,
                    not r.duration,
                    not r.temperature,
                    not r.denominator,
                    r.eligible,
                    _key("record", r.duplicate) if r.duplicate else None,
                )
                for k, r in rows.items()
            ),
        )
    db.executemany(
        "INSERT INTO external_checks VALUES (?,?,?,?,?,?,?,?)",
        ((_key("record", k), *f.values()) for k, f in flags.items()),
    )
    db.executemany(
        "INSERT INTO summary VALUES (?,?)",
        ((k, json.dumps(v, sort_keys=True, allow_nan=False)) for k, v in report.items()),
    )


def build_registry(outputs: Path, dest: Path) -> dict:
    """Write a separate pseudonymized SQLite index, never overwrite a source archive."""
    if dest.is_symlink() or dest.suffix not in {".sqlite", ".db", ".sqlite3"}:
        raise ValueError("Expected an independent SQLite file")
    if dest.exists() and dest.stat().st_size:
        with closing(sqlite3.connect(dest.resolve().as_uri() + "?mode=ro", uri=True)) as db:
            if db.execute("PRAGMA application_id").fetchone()[0] != APP_ID:
                raise ValueError("Refusing to overwrite unrelated database")
    report, cohorts, flags = _audit(outputs)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as temp:
        path = Path(temp) / "index.sqlite"
        with closing(sqlite3.connect(path)) as db, db:
            _index(db, cohorts, flags, report)
            if db.execute("PRAGMA integrity_check").fetchall() != [("ok",)]:
                raise ValueError("Registry failed integrity check")
        path.replace(dest)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    parser.add_argument("--dest", type=Path)
    args = parser.parse_args()
    result = build_registry(args.outputs, args.dest) if args.dest else run_audit(args.outputs)
    print(json.dumps(result, indent=2, allow_nan=False))
