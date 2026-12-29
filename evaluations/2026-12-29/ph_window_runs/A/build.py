"""Rebuild panel A in a new directory under A. No sequence data or source writes."""

import csv
import hashlib
import json
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from collect import (
    BB,
    CELIK,
    CORE,
    DOST,
    KD,
    KK,
    KO,
    KRON,
    KY,
    OKUDA,
    OUT,
    SNAP,
    SQLITE,
    SUP,
    V10,
    YAN,
    collect,
    ident,
    js,
    num,
    read,
    rejection,
    txt,
)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(p, rows, fields=None):
    columns = fields or list(rows[0])
    with p.open("x", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, columns, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def test_snapshot(out):
    with tempfile.TemporaryDirectory(dir=out) as td:
        t = Path(td)
        for script, args, name in [
            ("audit_legacy", [], "legacy"),
            ("audit_panels", [], "panels"),
            ("audit_groups", [t], "groups"),
            ("inventory", [], "inventory"),
            ("triage", [t], None),
        ]:
            payload = subprocess.check_output(
                [sys.executable, "-B", SNAP / (script + ".py"), *args]
            )
            if name:
                (t / (name + ".json")).write_bytes(payload)
        checked = {}
        for file in sorted(t.iterdir()):
            checked[file.name] = sha(file)
            assert sha(SNAP / file.name) == sha(file), file
        assert len(checked) == 8
    return checked


def split():
    core = []
    extra = []
    exclusions = []
    for r in collect():
        if not r.get("record_id"):
            exclusions.append(
                dict(
                    source_path=r["source_path"],
                    source_table=r["source_table"],
                    source_row_key=r["source_row_key"],
                    study=r["study"],
                    rule=r["exclude"],
                    destination="source_only",
                    retained_id="",
                )
            )
            continue
        fail = rejection(r)
        if not fail and 6 < r["ph"] < 8:
            fail = ["middle"]
        r["partition"] = (
            "unclassified"
            if r["ph"] is None
            else ("acid" if r["ph"] <= 6 else "base" if r["ph"] >= 8 else "middle")
        )
        r.pop("exclude", None)
        r["eligibility"] = "support" if fail else "descriptive"
        r["exclusion_reason"] = "|".join(fail)
        r["source_scope"] = "local_review_only"
        if fail:
            exclusions.append(
                dict(
                    source_path=r["source_path"],
                    source_table=r["source_table"],
                    source_row_key=r["source_row_key"],
                    study=r["study"],
                    rule=r["exclusion_reason"],
                    destination="support.csv",
                    retained_id=r["record_id"],
                )
            )
            extra.append(r)
        else:
            core.append(r)
    for group in (core, extra):
        group.sort(key=lambda r: (r["study"], r["material"], r["arm"], r["record_id"]))
    return core, extra, exclusions


def match_supplements(core, extra, excl):
    rows = core + extra
    refs = {r["record_id"] for r in core}

    def alias(r, path, key, rule):
        excl.append(
            dict(
                source_path=str(path),
                source_table=path.name,
                source_row_key=js(key),
                study=r["study"],
                rule=rule,
                destination="registry.csv" if r["record_id"] in refs else "support.csv",
                retained_id=r["record_id"],
            )
        )

    # Shared control values are counted once per material and reported residue.
    yan = {
        (r["material_label"].removeprefix("Yan2018_"), r["site"], r["hours"] / 24, r["value"]): r
        for r in rows
        if r["study"] == KY
    }
    sources = defaultdict(list)
    for i, x in enumerate(read(YAN), 2):
        if x["status"] != "reported":
            excl.append(
                dict(
                    source_path=str(YAN),
                    source_table=YAN.name,
                    source_row_key=js(i),
                    study=KY,
                    rule="yan_not_tested",
                    destination="source_only",
                    retained_id="",
                )
            )
            continue
        label = x["material"], x["author_residue"]
        sources[(*label, float(x["exposure_days"]), float(x["deamidation_percent"]))].append(i)
        sources[(*label, 0, float(x["unstressed_percent"]))].append(i)
    assert set(sources) == set(yan) and len(yan) == 74
    for key, indices in sources.items():
        alias(
            yan[key],
            YAN,
            indices,
            "duplicate_yan_control" if key[2] == 0 else "duplicate_yan_treated",
        )

    # Failed matches are left to D. Conditions with room temperature remain categorical.
    mapped = {
        "monomer": "monomer_area",
        "HMW": "high_molecular_weight_area",
        "IgG": "igg_area",
        "LC+HC": "reduced_lc_plus_hc",
    }
    original = {
        (r["endpoint"], r["value"], r["ph"], r["hours"]): r
        for r in extra
        if r["study"] == "10.3390/ph18040579" and r["material_label"] == "eculizumab originator"
    }
    for i, x in enumerate(read(CELIK), 2):
        key = (
            mapped[x["peak_assignment"]],
            num(x["mean_area_pct"]),
            num(x["stress_pH"]),
            num(x["duration_h"]),
        )
        if key in original:
            alias(original[key], CELIK, i, "duplicate_celik")
        else:
            excl.append(
                dict(
                    source_path=str(CELIK),
                    source_table=CELIK.name,
                    source_row_key=js(i),
                    study="10.3390/ph18040579",
                    rule="celik_RT_to_D" if key[2] else "celik_ref_to_D",
                    destination="D_review",
                    retained_id="",
                )
            )

    # Verify all 64 runs and 75 columns against both local copies; none is a new measurement.
    raw = read(KRON / "source_supplement5.csv", "cp1252")
    converted = Path("properties/sources/kronsbein.csv")
    assert raw == read(converted)
    index = {r["run"]: r for r in raw}
    metrics = {r["sample_id"]: r for r in read(DOST / "matched_readouts.tsv")}
    peptide = {
        (r["chain"] + ":" + r["reported_site"], r["modification"]): r
        for r in read(DOST / "peptide_ptms.tsv")
    }
    for r in rows:
        if r["study"] == KK:
            col = r["source_locator"].split(", ", 1)[1]
            assert index[r["arm"]][col] == r["raw_value"]
            assert num(index[r["arm"]]["pH"]) == r["ph"]
            r["alternate_path"] = str(converted)
            r["source_cell"] = js([r["arm"], col])
            alias(r, KRON / "source_supplement5.csv", [r["arm"], col], "verified_kronsbein_alias")
        if r["study"] == KD:
            if r["domain"] == "chemical":
                val = peptide[r["site"], r["endpoint"]][r["arm"] + "_pct"]
                key = [r["site"], r["endpoint"], r["arm"] + "_pct"]
            else:
                val = metrics[r["arm"]][r["endpoint"]]
                key = [r["arm"], r["endpoint"]]
            assert val == r["raw_value"], (val, r["raw_value"], key)
            r["source_cell"] = js(key)
            alias(r, Path(r["source_input"]), key, "verified_dostarlimab_alias")
    # These historical panels are not present in the 167 groups (distinct study or mid pH).
    for path, study, reason in [
        (
            "nistmab-deamidation/matched_site_observations.tsv",
            "10.1021/jasms.5c00457",
            "outside_source_list",
        ),
        ("zirabev-fda-ph75/paired_readouts.tsv", "FDA-BLA-761099", "middle_panel_only"),
    ]:
        p = SUP / path
        assert study not in {r["study"] for r in core}
        for i, _ in enumerate(read(p), 2):
            excl.append(
                dict(
                    source_path=str(p),
                    source_table=p.name,
                    source_row_key=js(i),
                    study=study,
                    rule=reason,
                    destination="source_only",
                    retained_id="",
                )
            )
    counts = Counter(r["rule"] for r in excl)
    assert [
        counts[k]
        for k in (
            "duplicate_yan_control",
            "duplicate_yan_treated",
            "duplicate_celik",
            "celik_RT_to_D",
            "verified_kronsbein_alias",
            "verified_dostarlimab_alias",
        )
    ] == [14, 60, 3, 5, 4800, 123], counts
    return dict(sorted(counts.items()))


def endpoint_group(r):
    if r.get("subendpoint"):
        return r["subendpoint"]
    if r["domain"] == "chemical":
        return "C-site" if r.get("site") else "C-global"
    if r["domain"] == "physical":
        if "CE-SDS" in r["method"]:
            return "P-chain"
        if r["endpoint"] == "melting_temperature":
            return "P-shape"
        if r["endpoint"] == "soluble_protein_concentration":
            return "P-soluble"
        return "P-assembly"
    return "F-other" if r["domain"] in ("functional", "function") else "charge_proxy"


def classify(core, extra):
    # Never promote to sequence-level or cross-study supervision.
    series = defaultdict(list)
    methods = defaultdict(set)
    controls = defaultdict(list)
    for r in extra:
        if r["role"] == "reference" and r["reference_id"]:
            controls[(r["reference_id"], r["method"], r["endpoint"], r["site"])].append(r)
    for r in core + extra:
        r["subendpoint"] = endpoint_group(r)
        r["control_record_id"] = ""
        links = controls[(r["reference_id"], r["method"], r["endpoint"], r["site"])]
        if len(links) == 1 and r["role"] != "reference":
            r["control_record_id"] = links[0]["record_id"]
        missing = [
            k
            for k in (
                "ph",
                "temperature_c",
                "hours",
                "method",
                "denominator",
                "unit",
                "parent_id",
                "batch",
                "reference_id",
                "return_ph",
                "post_delay_h",
                "uncertainty",
                "value",
            )
            if txt(r[k]) == ""
        ]
        r["missing_fields"] = "|".join(missing)
        r["missing_reason"] = "not_resolved_in_snapshot" if missing else ""
        if r["domain"] == "chemical" and not r.get("site"):
            r["missing_reason"] = "site_not_localized_or_aggregate"
        r["comparable"] = 0
        r["evaluable"] = 0
        r["series_id"] = ""
        r["method_group"] = ""
        if r["eligibility"] == "support":
            continue
        gate = []
        if not r["parent_id"]:
            gate.append("parent_unresolved")
        if r["identity"] not in (
            "named_product",
            "named_construct",
            "verified_reconstructed",
            "verified_complete",
        ):
            gate.append("identity_incomplete")
        if r["stage"] in ("unknown", "post_exposure_unspecified"):
            gate.append("stage_unresolved")
        if any(not txt(r[k]) for k in ("method", "denominator", "unit", "endpoint")):
            gate.append("metric_incomplete")
        if r["domain"] == "chemical" and not r.get("site"):
            gate.append("site_unresolved")
        r["gate_reason"] = "|".join(gate)
        if gate:
            continue
        method_group = ident(
            "meth",
            *(
                r[k]
                for k in (
                    "study",
                    "material",
                    "matrix",
                    "batch",
                    "stage",
                    "method",
                    "endpoint",
                    "site",
                    "unit",
                    "denominator",
                    "return_ph",
                )
            ),
        )
        series_id = ident("series", method_group, r["ph"], r["temperature_c"], r["context_json"])
        r["method_group"] = method_group
        r["series_id"] = series_id
        methods[method_group].add(r["group_id"])
        series[series_id].append(r)
    for r in core:
        if r["gate_reason"]:
            continue
        if len(methods[r["method_group"]]) < 2:
            r["gate_reason"] = "one_condition_only"
            continue
        r["eligibility"] = "within_method"
        r["comparable"] = 1
        records = series[r["series_id"]]
        times = {s["hours"] for s in records}
        if len(times) >= 3 and len(times) == len(records):
            r["evaluable"] = 1
            r["eligibility"] = "within_time_diagnostic"
        else:
            r["gate_reason"] = "no_unique_three_time_grid"


def counts(rows):
    return dict(
        readouts=len(rows),
        groups=len({r["group_id"] for r in rows}),
        materials=len({(r["study"], r["material"]) for r in rows}),
        studies=len({r["study"] for r in rows}),
        physical=sum(r["domain"] == "physical" for r in rows),
        chemical=sum(r["domain"] == "chemical" for r in rows),
    )


def coverage(core):
    by_material = defaultdict(list)
    for r in core:
        by_material[(r["study"], r["material"])].append(r)
    snapshot = {(r["study"], r["material"]): r for r in read(SNAP / "materials.csv")}
    assert set(snapshot) == set(by_material)
    result = []
    for key, rows in sorted(by_material.items()):
        grid = defaultdict(set)
        for r in rows:
            grid[r["ph"], r["temperature_c"]].add(r["hours"])

        def tags(col, rows=rows):
            return "|".join(sorted({txt(r.get(col)) for r in rows if r.get(col)}))

        ph = sorted({r["ph"] for r in rows})
        time_count = max(len(v) for v in grid.values())
        old = snapshot[key]
        assert time_count == int(old["max_hours_count_at_same_ph_temp"])
        assert ph == [float(x) for x in old["ph_grid"].split("|")]
        assert len({r["group_id"] for r in rows}) == int(old["groups"])
        result.append(
            dict(
                study=key[0],
                material=key[1],
                parent_id=tags("parent_id"),
                family=tags("family"),
                matrix=tags("matrix"),
                identity=tags("identity"),
                ph_grid="|".join(map(str, ph)),
                ph_count=len(ph),
                single_ph=int(len(ph) == 1),
                max_hours_count_at_same_ph_temp=time_count,
                multi_time=int(time_count > 1),
                ph_temperature_hours=js([[p, t, sorted(v)] for (p, t), v in sorted(grid.items())]),
                stages=tags("stage"),
                endpoints=tags("endpoint"),
                methods=tags("method"),
                groups=int(old["groups"]),
                readouts=len(rows),
                comparable=sum(r["comparable"] for r in rows),
                evaluable=sum(r["evaluable"] for r in rows),
                gaps=tags("gate_reason"),
            )
        )
    assert len(result) == 85 and sum(x["single_ph"] for x in result) == 80
    assert sum(x["multi_time"] for x in result) == 13
    return result


def verify(rows, extra, exclusions, materials):
    all_items = rows + extra
    index = {r["record_id"]: r for r in all_items}
    assert len(all_items) == len(index)
    assert len(
        {(r["source_path"], r["source_table"], r["source_row_key"]) for r in all_items}
    ) == len(index)
    for r in all_items:
        if r["control_record_id"]:
            ctrl = index[r["control_record_id"]]
            assert ctrl["role"] == "reference" and ctrl["reference_id"] == r["reference_id"]
        assert r["record_id"] == ident(
            "rec", r["source_path"], r["source_table"], r["source_row_key"]
        )
    assert all(r["source_row_key"] and r["source_locator"] and r["source_path"] for r in rows)
    for row in exclusions:
        assert row["retained_id"] in index or not row["retained_id"]
    expected = {
        (
            r["study"],
            r["material"],
            r["arm"],
            float(r["ph"]),
            float(r["temperature_c"]),
            float(r["hours"]),
        ): r
        for r in read(SNAP / "groups.csv")
    }
    middle = [r for r in extra if r["exclusion_reason"] == "middle"]
    got = defaultdict(Counter)
    for r in rows + middle:
        key = tuple(r[k] for k in ("study", "material", "arm", "ph", "temperature_c", "hours"))
        got[key][r["domain"]] += 1
        assert r["partition"] == expected[key]["partition"]
        if r["comparable"]:
            assert all(r[k] for k in ("method", "endpoint", "unit", "denominator", "parent_id"))
            assert r["stage"] not in ("unknown", "post_exposure_unspecified")
        if r["evaluable"]:
            assert r["comparable"]
    assert set(expected) == set(got)
    diffs = []
    for key, item in expected.items():
        for k in ("physical", "chemical"):
            if got[key][k] != int(item[k]):
                diffs.append([key, k, item[k], got[key][k]])
    assert not diffs, diffs
    assert counts(rows) == dict(
        readouts=3937, groups=167, materials=85, studies=15, physical=194, chemical=3743
    )
    assert Counter(r["partition"] for r in expected.values()) == dict(acid=62, base=105, middle=40)
    assert (
        len(
            {r["group_id"] for r in rows if r["domain"] == "physical"}
            & {r["group_id"] for r in rows if r["domain"] == "chemical"}
        )
        == 64
    )
    assert len(rows) + len(middle) == 5229
    assert len(materials) == 85
    assert all(r["control_record_id"] for r in rows if r["study"] in (KO, KY))
    variant = [r for r in rows if r["source_table"] == "variant_confirmation"]
    assert Counter(r["site"] for r in variant) == {"N28": 5, "N30": 3}
    assert all(r["site"].lower() + "_increase_raw" in r["source_row_key"] for r in variant)
    assert not any(
        r["temperature_raw"] == "RT" or r["domain"] not in ("chemical", "physical") for r in rows
    )
    assert all(r["temperature_c"] is None for r in extra if r["temperature_raw"] == "RT")
    assert sum(r["study"] == KY and r["role"] == "reference" for r in extra) == 14
    assert sum(r["study"] == KY for r in rows) == 60
    summary = {}
    for k, include in [("with_Kronsbein", True), ("without_Kronsbein", False)]:
        chosen = [r for r in rows if include or r["study"] != KK]
        full = [r for r in rows + middle if include or r["study"] != KK]
        summary[k] = dict(
            full=counts(full),
            edge=counts(chosen),
            same_method=counts([r for r in chosen if r["comparable"]]),
            time_diagnostic=counts([r for r in chosen if r["evaluable"]]),
        )
    assert summary["without_Kronsbein"]["edge"]["readouts"] == 385
    assert summary["without_Kronsbein"]["edge"]["groups"] == 119
    return summary


def samples(rows, extra):
    data = []
    for study, domain, role in [
        (KO, "physical", "treated"),
        (KY, "chemical", "treated"),
        (KY, "chemical", "reference"),
        (KK, "physical", "treated"),
    ]:
        source = extra if role == "reference" else rows
        if role == "reference":
            rec = next(r for r in source if r["record_id"] == data[1]["control_record_id"])
        else:
            rec = next(r for r in source if r["study"] == study and r["domain"] == domain)
        data.append(rec)
    data.append(
        next(
            r
            for r in extra
            if r["source_table"] == "bbody" and r["raw_value"] == "ND" and r["role"] == "treated"
        )
    )
    return data


def main(out):
    if OUT.resolve() not in out.resolve().parents:
        raise ValueError("Use a new subdirectory of " + str(OUT))
    out.mkdir(parents=True, exist_ok=False)
    inputs = sorted(
        {
            SQLITE,
            V10,
            YAN,
            OKUDA,
            BB / "sample_arms.tsv",
            BB / "assay_readouts.tsv",
            CELIK,
            KRON / "README.md",
            KRON / "source_supplement5.csv",
            Path("properties/sources/kronsbein.csv"),
            DOST / "matched_readouts.tsv",
            DOST / "peptide_ptms.tsv",
            DOST / "README.md",
            SUP / "nistmab-deamidation/matched_site_observations.tsv",
            SUP / "zirabev-fda-ph75/paired_readouts.tsv",
            Path("properties/sources/v7_form/ph_sec.csv"),
            Path("outputs/properties/v3/dicara.xml"),
            Path("outputs/properties/v4/11880144.xml"),
            Path("outputs/properties/v6/documents/20261218/open/PMC11343937/PMC11343937.1.xml"),
            Path("datasets/alkaliprotein/endpoint_registry.py"),
            Path("properties/catalog.py"),
            Path("properties/panels.py"),
            SNAP / "return.csv",
            SNAP / "return.json",
            *SNAP.glob("audit_*.py"),
            SNAP / "inventory.py",
            SNAP / "triage.py",
            *[
                SNAP / n
                for n in (
                    "groups.csv",
                    "groups.json",
                    "materials.csv",
                    "local_sources.csv",
                    "panels.json",
                    "legacy.json",
                    "inventory.json",
                    "screening.csv",
                    "leads.csv",
                    "queries.csv",
                    "primary/papers.csv",
                    "primary/cells.csv",
                )
            ],
        }
    )
    hashes = {str(p): sha(p) for p in inputs}
    baseline = test_snapshot(out)
    legacy = json.loads((SNAP / "legacy.json").read_text())
    frozen_counts = [
        legacy["all_rows"],
        legacy["all_physical_or_chemical"],
        legacy["non_enzyme_physical_or_chemical"]["rows"],
        legacy["point_with_ph_temp_and_positive_duration"]["rows"],
    ]
    assert frozen_counts == [3942, 257, 231, 157]
    core, extra, excl = split()
    alias_counts = match_supplements(core, extra, excl)
    classify(core, extra)
    cov = coverage(core)
    summary = verify(core, extra, excl, cov)
    fields = CORE + sorted(set().union(*(set(r) for r in core + extra)) - set(CORE))
    demo = samples(core, extra)
    write(out / "examples.csv", demo, fields)
    assert [x["record_id"] for x in read(out / "examples.csv")] == [r["record_id"] for r in demo]
    write(out / "registry.csv", core, fields)
    write(out / "support.csv", extra, fields)
    write(
        out / "exclusions.csv", sorted(excl, key=lambda x: (x["source_path"], x["source_row_key"]))
    )
    write(out / "coverage.csv", cov)
    write(out / "single_ph.csv", [r for r in cov if r["single_ph"]])
    write(out / "multi_time.csv", [r for r in cov if r["multi_time"]])
    assert hashes == {str(p): sha(p) for p in inputs}
    details = dict(
        input_sha256=hashes,
        snapshot_identical=baseline,
        legacy_funnel=frozen_counts,
        by_scope=summary,
        matched_groups=207,
        group_differences=0,
        both_domains=64,
        edge_partition=dict(acid=62, base=105),
        rows=len(core),
        support=len(extra),
        dispositions=len(excl),
        reason_counts=alias_counts,
        single_ph=sum(q["single_ph"] for q in cov),
        multi_time=sum(q["multi_time"] for q in cov),
        by_eligibility=Counter(r["eligibility"] for r in core),
        by_source_table=Counter(r["source_table"] for r in core),
        output_sha256={p.name: sha(p) for p in sorted(out.glob("*.csv"))},
    )
    (out / "audit.json").write_text(json.dumps(details, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(summary, indent=2))
    print(
        "Checked", len(core), "edge readings,", len(extra), "support,", len(excl), "dispositions."
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
