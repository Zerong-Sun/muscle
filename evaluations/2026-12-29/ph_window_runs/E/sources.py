"""Replicate five public-source checks. No sequences exported."""

import argparse
import csv
import hashlib
import io
import json
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import duckdb

HERE = Path(__file__).resolve().parent
Q = HERE.parents[1] / "ph_window"
V10 = Path("outputs/properties/v10/local/properties.duckdb")
HEADERS = (
    "source_id version endpoint unit matrix reference n_raw n_eligible n_parent "
    "identity_status allowed_use limitation licence locator"
)
PUBLIC = {
    "lysate": ("10.1093/jimb/kuag016", "PMC13339084"),
    "K-Pro": ("10.1006/jmbi.2000.3517", ""),
    "CamSol": ("10.1093/bib/bbad004", "PMC10025429"),
    # The preprint PMCID is a lead. It does not uniquely identify the data release.
    "Martell": ("", "PMC12642396"),
}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(out, name, header, rows):
    with (out / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def doi(value):
    token = (value or "").strip().lower().removeprefix("https://doi.org/")
    return token if token.startswith("10.") and "/" in token else ""


def audit_sources(db, out, reviews):
    # Map every return row via its PMCID, never by the author's short label.
    catalog = db.execute("select pmcid, doi from v10_catalog").fetchall()
    leads = read(Q / "leads.csv")
    papers = read(Q / "primary/papers.csv")
    reference = [*catalog, *((r["pmcid"], r["doi"]) for r in leads)]
    panel = read(Q / "return.csv")
    groups = read(Q / "groups.csv")
    panel_ids = {(r["study"], r["pmcid"]) for r in panel}
    assert len(panel) == 40 and len(panel_ids) == 2
    local = {("groups.csv", r["study"], "", doi(r["study"])) for r in groups}
    assert len(local) == 15 and sum(bool(r[3]) for r in local) == 13
    for study, pmcid in panel_ids:
        links = {doi(d) for p, d in reference if p == pmcid and doi(d)}
        assert len(links) == 1, (study, pmcid, links)
        local.add(("return.csv", study, pmcid, links.pop()))
    assert {r[3] for r in local if r[0] == "return.csv"} == {
        "10.1080/19420862.2025.2553622",
        "10.3390/ph18121846",
    }
    main = {r[3] for r in local if r[3]}
    assert len(main) == 15
    for item in reviews:
        folder, file = item.split("/")
        path = HERE.parent / folder / file
        handoff = json.loads(path.with_name("handoff.json").read_text())
        assert handoff["status"] == "ready" and file in handoff["files"]
        if handoff.get("sha256", {}).get(file):
            assert hashlib.sha256(path.read_bytes()).hexdigest() == handoff["sha256"][file]
        for r in read(path):
            study = r.get("doi") or r["study"]
            local.add((item, study, r.get("pmcid", ""), doi(study)))
    # Keep regulatory/patent IDs even when no DOI is available.
    save(out, "reference_sources.csv", "input study pmcid doi", sorted(local))
    scopes = {
        "groups.csv + return.csv": (main, {r[1] for r in panel_ids}),
        "primary/papers.csv": (
            {doi(r["doi"]) for r in papers},
            {"PMC" + r["pmcid"] for r in papers},
        ),
        "v10_catalog": ({doi(d) for _, d in catalog}, {p for p, _ in catalog}),
        "leads.csv (bibliography)": ({doi(r["doi"]) for r in leads}, {r["pmcid"] for r in leads}),
    }
    for item in reviews:
        scopes[item] = (
            {r[3] for r in local if r[0] == item},
            {r[2] for r in local if r[0] == item},
        )
    therm = db.execute("""select distinct m.pmid, s.doi from multi_ph m
        left join stability s using(endpoint,parent_hash,child_hash,pmid)""").fetchall()
    assert len(therm) == 84 and sum(bool(doi(d)) for _, d in therm) == 81
    sources = {k: ({d} - {""}, {p} - {""}) for k, (d, p) in PUBLIC.items()}
    sources["thermal"] = ({doi(d) for _, d in therm if doi(d)}, set())
    rows = []
    for label, (ids, pmcs) in sources.items():
        for scope, (local_ids, local_pmc) in scopes.items():
            hits = ids & local_ids
            pmc_hits = pmcs & local_pmc
            if scope == "groups.csv + return.csv":
                assert not hits and not pmc_hits, "Review new primary overlap before release"
            rows.append(
                (
                    label,
                    scope,
                    len(ids),
                    len(local_ids - {""}),
                    "|".join(sorted(hits)),
                    "|".join(sorted(pmc_hits)),
                    "unknown" if not ids else "partial" if label == "thermal" else "available",
                )
            )
    save(
        out,
        "source_matches.csv",
        "source_id target n_source_doi n_target_doi matched_doi matched_pmcid source_doi_coverage",
        rows,
    )


def thermal_detail(db, out, overview):
    # Count separate indices first. Hashes and publications overlap between endpoints.
    stats = db.execute("""
        select endpoint, count(*), count(distinct parent_hash), count(distinct child_hash),
               count(distinct pmid), count(*) filter(is_edge),
               count(distinct parent_hash) filter(is_edge),
               count(distinct child_hash) filter(is_edge),
               count(distinct pmid) filter(is_edge)
        from (select *, ph_min<=6 and ph_max>=8 as is_edge from multi_ph)
        group by endpoint order by endpoint
    """).fetchall()
    assert {r[0]: r[5:] for r in stats} == {
        "tm": (21, 5, 21, 7),
        "dg": (44, 6, 41, 6),
        "ddg": (43, 5, 40, 5),
    }
    assert sum(r[1] for r in stats) == overview[6] and sum(r[5] for r in stats) == overview[7]
    rows = []
    for ep, n, raw_parent, raw_child, raw_pmid, cross, parent, child, pmid in stats:
        rows.append(
            (
                *overview[:2],
                ep,
                *overview[3:6],
                n,
                cross,
                parent,
                *overview[9:],
                raw_parent,
                raw_child,
                raw_pmid,
                child,
                pmid,
            )
        )
    save(
        out,
        "thermal_endpoints.csv",
        HEADERS + " n_raw_parent n_raw_child n_raw_pmid n_cross_child n_cross_pmid",
        rows,
    )


def audit(out, s4, refresh, reviews=()):
    out.mkdir(exist_ok=True, parents=True)
    expected = json.loads((Q / "audit_public.json").read_text())
    public = out / "verified_public.json"
    if refresh:
        actual = subprocess.check_output([sys.executable, str(Q / "audit_public.py")])
        assert json.loads(actual) == expected, "Source changed: review separately"
        public.write_bytes(actual)
    else:
        assert json.loads(HERE.joinpath("verified_public.json").read_text()) == expected
        if not public.exists():
            public.write_bytes((HERE / "verified_public.json").read_bytes())
    check = subprocess.check_output([sys.executable, str(Q / "primary/inspect_camsol.py"), str(s4)])
    selected = read(Q / "primary/camsol.csv")
    assert list(csv.DictReader(io.StringIO(check.decode()))) == selected
    with zipfile.ZipFile(s4) as z:
        assert z.testzip() is None
        doc = ET.fromstring(z.read("word/document.xml"))
    rows = doc.findall(".//{*}tbl")[3].findall("{*}tr")
    mids = []
    for r in selected:
        tr = int(r["docx_tr_1based"])
        name, ph, y, lo, hi = [
            "".join(c.itertext()).strip() for c in rows[tr - 1].findall("{*}tc")
        ][:5]
        assert (name, ph) == (r["material"], r["ph"])
        is_number = r["numeric_midpoint"] == "1"
        mids.append((tr, name, ph, r["type"], y if is_number else "", lo, hi, "PEG %"))
    assert len(mids) == 51 and sum(bool(r[4]) for r in mids) == 44
    assert len(set(r[1:3] for r in mids)) == 42
    save(out, "camsol_local.csv", "source_row material ph type midpoint lower upper unit", mids)
    a = expected["acid_lysate"]
    f = a["with_support_without_disputed_5_8"]
    counts = []
    for section in ("all", "no_catalytic_flags", "with_support"):
        v = a[section]
        counts.append(
            ("lysate", section, v["ids"], v["nonreference_values"], "S4 unique identifier")
        )
    for section in ("with_support", "with_support_without_disputed_5_8"):
        v = a[section]
        counts.append(
            (
                "lysate",
                section + "_ref",
                v["same_reference_ids"],
                v["same_reference_nonreference_values"],
                "positive raw sample and common reference",
            )
        )
    counts.append(
        (
            "lysate",
            "two_unique_peptides",
            f["same_reference_min_two_unique_peptides_ids"],
            f["same_reference_min_two_unique_peptides_values"],
            "nonreference ratio only",
        )
    )
    assert [(r[2], r[3]) for r in counts] == [
        (1675, 11795),
        (624, 4450),
        (232, 1697),
        (227, 1660),
        (227, 1441),
        (175, 1198),
    ]
    k = expected["kpro"]
    ag = expected["aggregation"]
    assert k["rows"] == 1529 and k["distinct_construct_keys"] == k["alkaline_numeric_kf"] == 44
    assert k["alkaline_parent_count"] == 1
    assert ag["distinct_encodings"] == ag["rows"] == 13853
    counts.extend(
        [
            ("K-Pro", "alkaline", 44, 44, "one parent"),
            ("CamSol", "nonenzyme", 7, 51, "42 material/pH keys incl. seven qualitative cells"),
            ("CamSol", "numeric", len({r[1] for r in mids if r[4]}), 44, "numeric PEG1/2"),
            ("Martell", "unfiltered", 13853, 13853, "no nonenzyme validation"),
        ]
    )
    db = duckdb.connect(str(V10), read_only=True)
    base = (
        "select count(*),count(distinct parent_hash),"
        "count(distinct child_hash),count(distinct pmid) from multi_ph"
    )
    edges = " where ph_min<=6 and ph_max>=8"
    assert db.execute(base).fetchone() == (522, 39, 363, 84)
    assert db.execute(base + edges).fetchone() == (108, 9, 53, 11)
    key = "select count(distinct m.{0}) from multi_ph m join chains c on m.{0}=c.sequence_sha256"
    assert [db.execute(key.format(k)).fetchone()[0] for k in ("parent_hash", "child_hash")] == [
        1,
        0,
    ]
    assert db.execute(key.format("parent_hash") + edges).fetchone()[0] == 0
    assert (
        db.execute("select count(*) from multi_ph join v10_catalog using(pmid)").fetchone()[0] == 0
    )
    audit_sources(db, out, reviews)
    counts.extend(
        [
            ("thermal", "multi_ph", 363, 522, "39 parent hashes, 84 PMID"),
            ("thermal", "cross_bins", 53, 108, "9 parent hashes, 11 PMID"),
        ]
    )
    for ep, n in db.execute(
        "select endpoint,count(*) from multi_ph" + edges + " group by 1 order by 1"
    ).fetchall():
        counts.append(("thermal", ep, "", n, "cross bins index entries"))
    save(out, "filter_counts.csv", "source_id step distinct_keys n_values scope", counts)

    v = expected["inputs"]
    aux = [
        (
            "lysate",
            "2026_04",
            "relative_solubility",
            "ratio",
            "lysate",
            "pH6.8",
            11795,
            1198,
            "",
            "175 noncatalytic candidates",
            "within-study only",
            "24/48 h and 5.6/5.8 conflicts",
            "article CC BY 4.0; check SI terms",
            "https://doi.org/10.1093/jimb/kuag016",
        ),
        (
            "K-Pro",
            v["kpro"]["sha256"],
            "ln(kf)_H2O",
            "ln(rate)",
            "TNfn3",
            "assay column pH5",
            1529,
            44,
            1,
            "annotation support",
            "one-parent rate",
            "method pH12.4 not rate assay pH",
            "check redistribution",
            "https://folding.biofold.org/k-pro/data.html",
        ),
        (
            "CamSol",
            selected[0]["xml_sha256"],
            "PEG1/2",
            "PEG %",
            "formulation",
            "S4",
            len(rows) - 2,
            44,
            "",
            "7 materials",
            "relative solubility only",
            "7 qualitative cells",
            "CC BY-NC 4.0",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC10025429/",
        ),
        (
            "Martell",
            "5ab3cb5dc7c1cfe4524f94351b64f7cb2fa5a2f8",
            "soluble_change",
            "log2 fold change",
            "isolated domains",
            "pH4 single condition",
            13853,
            "",
            "",
            "unresolved",
            "quarantine",
            "no recovery or nonenzyme filter",
            "check dataset licence",
            v["aggregates"]["source"],
        ),
        (
            "thermal",
            "V10",
            "Tm/dG/ddG",
            "index",
            "mixed",
            "multi_ph",
            522,
            108,
            9,
            "mixed",
            "cross-bin lookup only",
            "no protocol equivalence",
            "catalog_card.md CC BY 4.0",
            "properties/catalog_card.md",
        ),
    ]
    save(out, "auxiliary_tasks.csv", HEADERS, aux)
    thermal_detail(db, out, aux[-1])
    db.close()
    comparisons = [
        (
            "thermal",
            "all 522",
            "1 parent / 0 child hash matches V10 chains",
            "parent outside cross-bin; 81/84 DOI known, 0 matches vs groups + return; "
            "no shared PMID with v10_catalog",
            "exclude match",
        ),
        (
            "thermal",
            "108 cross-bin",
            "0 chain hashes",
            "no known DOI overlap with groups + return",
            "unknown homologs; isolate",
        ),
    ]
    for label, scope in [
        ("lysate", "lysate"),
        ("K-Pro", "single parent"),
        ("CamSol", "albumin, IgG identities unresolved"),
        ("Martell", "domain IDs not verified"),
    ]:
        source_doi = PUBLIC[label][0]
        comparisons.append(
            (
                label,
                scope,
                "no DOI match vs groups + return" if source_doi else "unknown",
                source_doi or "preprint PMCID only; dataset DOI unresolved",
                "isolate; parent identity unresolved vs panel",
            )
        )
    save(out, "overlap.csv", "source_id scope match evidence action", comparisons)
    (out / "verified_s4.json").write_text(
        json.dumps(
            dict(
                docx_sha256=hashlib.sha256(s4.read_bytes()).hexdigest(),
                docx_url=selected[0]["docx_url"],
                crc="ok",
                rows=len(rows) - 2,
                nonenzyme_rows=51,
                numeric=44,
                material_ph_keys=42,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, default=HERE)
    p.add_argument("--s4", type=Path, required=True)
    p.add_argument("--refresh", action="store_true")
    p.add_argument(
        "--reviews",
        nargs="*",
        default=[],
        choices=[
            "A/registry.csv",
            "B/recovery_stages.csv",
            "C/alkaline_gaps.csv",
            "C/source_review.csv",
            "D/source_review.csv",
            "F/mixtures.csv",
        ],
    )
    args = p.parse_args()
    audit(args.out, args.s4, args.refresh, args.reviews)
