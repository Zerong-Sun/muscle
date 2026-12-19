"""Retrospective source-year screens. No dates inferred from IDs or filesystem metadata."""

import argparse
import json
import re
from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path

import dry_evidence_registry as registry

# Each reviewed citation must still accompany the original panel in the frozen manifest.
FAMILY = "enzyme-family-validation/sources/"
PAPERS = "enzyme-residual-benchmark/sources/literature"
CITATIONS = {
    "10.1128/AEM.71.6.3285-3293.2005": (
        FAMILY + "glcdh-iwg3",
        "admitted-baik2005-glcdh.csv",
        "2005 年论文",
    ),
    "10.5458/jag.54.77": (FAMILY + "followup", "admitted-amy-k38-joint.csv", "2007 原文 Fig. 2"),
    "10.1186/s12896-016-0310-9": (PAPERS, "bai2016_xyn11alc.csv", "2016 Fig. 2B"),
    "10.1007/s13205-022-03339-4": (
        PAPERS,
        "joint-stress/prabmark2022_ctcel6a.csv",
        "Prabmark 2022 图 1 和图 4",
    ),
}
# Reviewed publication credits in the archive. No year is parsed from a DOI.
CREDITS = {
    "10.7554/eLife.102788": 2025,
    "10.3390/purification2020004": 2026,
    "10.4014/jmb.2111.11017": 2022,
    "10.1002/pro.398": 2010,
    "10.1271/bbb.65.409": 2001,
    "10.1093/protein/2.8.571": 1989,
    "10.1074/jbc.M305926200": 2003,
    "10.1016/j.jbc.2023.104910": 2023,
    "10.1107/S1744309110049067": 2011,
}
YEAR = re.compile(r"\b(?:19|20)\d{2}\b")
ENDPOINTS = {
    "Monomer peak area fraction": "sec_monomer_fraction",
    "Aggregate peak area fraction": "sec_aggregate_fraction",
    "Low-molecular-weight SEC fragment peak area fraction": "sec_fragment_fraction",
    "Micrographs with fibrils, blinded observer 1": "fibril_image_count",
    "Parent peak area fraction": "parent_peak_fraction",
    "Deamidation peak area fraction": "deamidation_peak_fraction",
    "Normalized glucagon parent peak area fraction": "normalized_parent_fraction",
    "Oxytocin degraded": "degraded_fraction",
    "multivalent saccharide-binding function measured by hemagglutination titer": "titer",
    "Aged/fresh EC50 ratio (reported interval)": "ec50_fold_interval",
    "remaining dynamic binding capacity at 1% breakthrough": "dbc1_retention",
}


def _citation_years(outputs, manifest, raw, dated, hashes):
    expanded = dict(dated)
    anchors = {}
    for source, (folder, filename, anchor) in CITATIONS.items():
        panel = Path("alkali-next") / folder / filename
        note = Path("alkali-next") / folder / "README.md"
        key = str("outputs" / panel)
        if (
            registry._hash(outputs / panel) != manifest["known_inputs"][key]
            or anchor not in (outputs / note).read_text()
        ):
            raise ValueError("Archived panel or citation changed")
        hashes["citation_" + note.parent.name] = registry._hash(outputs / note)
        anchors[source] = (key, int(YEAR.search(anchor).group()))
    for k, row in raw.items():
        source = row["source_id"]
        if source in anchors:
            expected, year = anchors[source]
            if row["input_path"] != expected or row["study_id"] != source:
                raise ValueError("Unmatched panel citation")
        elif source in CREDITS:
            year = CREDITS[source]
            if YEAR.findall(row["rights_basis"]) != [str(year)]:
                raise ValueError("Unmatched publication credit")
        else:
            continue
        if expanded.setdefault(k, year) != year:
            raise ValueError("Conflicting publication years")
    return expanded


def _screen(years, local, raw, legacy):
    def task(k):
        return local[k].endpoint, raw[k]["unit"]

    def scale(k):
        return (*task(k), raw[k]["denominator"])

    def relations(k):
        r = local[k]
        # Archived fingerprints exclude matches conservatively without upgrading chain evidence.
        keys = {
            ("source", r.source.casefold()),
            ("source", r.study.casefold()),
            ("family", raw[k]["family_id"]),
            ("related", r.related),
            ("construct", r.construct),
            ("construct", r.parent),
            ("record", k),
            ("record", r.duplicate),
        }
        keys.update(("chain", s) for s in legacy.get(k, r).chains)
        return {(kind, value) for kind, value in keys if value}

    known = set(years)
    links = {k: relations(k) for k in known}
    eligible = {k for k, r in local.items() if r.eligible}
    direct = eligible & known
    cuts = []
    ever_isolated = set()
    for left, right in pairwise(sorted(set(years.values()))):
        early = {k for k in known if years[k] <= left}
        late = known - early
        before = direct & early
        after = direct & late
        historical = {item for k in early for item in links[k]}
        independent = set(late)
        # A later row can link the rest of its study to a historical chain.
        while linked := {k for k in independent if not historical.isdisjoint(links[k])}:
            independent.difference_update(linked)
            historical.update(item for k in linked for item in links[k])
        early_tasks = {task(k) for k in early}
        early_scales = {scale(k) for k in early if raw[k]["denominator"]}
        prior_scales = {scale(k) for k in before if raw[k]["denominator"]}
        prior_protocols = {(scale(k), raw[k]["readout_id"]) for k in before}
        same = {k for k in late if task(k) in early_tasks}
        comparable = {k for k in same if scale(k) in early_scales}
        matched = {k for k in after if scale(k) in prior_scales}
        isolated = matched & independent
        ever_isolated.update(isolated)
        cuts.append(
            dict(
                through=left,
                next_year=right,
                earlier=len(early),
                later=len(late),
                same_task_unit=len(same),
                same_denominator=len(comparable),
                isolated_same_denominator=len(comparable & independent),
                eligible_earlier=len(before),
                eligible_later=len(after),
                eligible_matching=len(matched),
                eligible_isolated=len(isolated),
                eligible_isolated_studies=len({local[k].study for k in isolated}),
                eligible_isolated_same_readout=sum(
                    (scale(k), raw[k]["readout_id"]) in prior_protocols for k in isolated
                ),
                eligible_with_two_prior_studies=sum(
                    len({local[i].study for i in before if scale(i) == scale(k)}) >= 2
                    for k in isolated
                ),
            )
        )
    return dict(
        dated=len(known),
        undated=len(local) - len(known),
        studies=len({local[k].study for k in known}),
        eligible_total=len(eligible),
        eligible_dated=len(direct),
        eligible_dated_studies=len({local[k].study for k in direct}),
        eligible_undated=len(eligible - direct),
        eligible_by_year=dict(sorted(Counter(str(years[k]) for k in direct).items())),
        eligible_by_task=dict(sorted(Counter(local[k].endpoint for k in direct).items())),
        date_boundaries=cuts,
        boundaries_with_isolated_eligible=sum(bool(c["eligible_isolated"]) for c in cuts),
        unique_isolated_eligible_by_task=dict(
            sorted(Counter(local[k].endpoint for k in ever_isolated).items())
        ),
        independent_time_performance="not_estimable",
    )


def _external_screen(outputs, cohorts, flags, expected):
    directory = outputs / "alkaliprotein" / registry.EXTERNAL
    _, _, raw = registry._external(directory, {})
    panel = {
        k: r for k, r in cohorts["external"].items() if not flags[k]["linked_to_prior_evidence"]
    }
    if registry._summary(panel) != expected:
        raise ValueError("Changed external population")
    current = {r.endpoint for r in cohorts["local"].values()}
    eligible = {r.endpoint for r in cohorts["local"].values() if r.eligible}
    years = defaultdict(Counter)
    paired = defaultdict(set)
    endpoints = Counter()
    for k, r in panel.items():
        row = raw[k]
        if r.endpoint.startswith("Site-specific ") and "deamidation" in r.endpoint:
            name = "site_deamidation_fraction"
        else:
            name = ENDPOINTS[r.endpoint]
        years[str(r.year)][row["domain"]] += 1
        endpoints[name] += 1
        key = tuple(
            row[f]
            for f in (
                *registry.external.IDENTITY,
                "condition_group",
                *registry.external.EXPOSURE,
                "duration_h",
            )
        )
        paired[key].add(row["domain"])
    return dict(
        retained=len(panel),
        studies=expected["studies"],
        related_groups=expected["related_groups"],
        by_year_domain=dict(sorted((year, dict(c)) for year, c in years.items())),
        by_endpoint=dict(sorted(endpoints.items())),
        by_model_task=dict(Counter(raw[k]["model_task"] for k in panel)),
        domains=dict(Counter(raw[k]["domain"] for k in panel)),
        numeric_exposure=expected["full_numeric_exposure"],
        reported_denominator=sum(r.denominator for r in panel.values()),
        reading_ranges=sum(bool(raw[k]["reading_min"]) for k in panel),
        author_intervals=sum(bool(raw[k]["lower"] and raw[k]["upper"]) for k in panel),
        clusters=len(paired),
        physical_and_chemical=sum(
            {"physical", "chemical"} <= present for present in paired.values()
        ),
        all_domains=sum(len(present) == 3 for present in paired.values()),
        local_task_links=sum(raw[k]["model_task"] in current for k in panel),
        eligible_task_links=sum(raw[k]["model_task"] in eligible for k in panel),
        distinctive_same_condition_pairs=registry._pairs(panel)["resolved"],
    )


def run_audit(outputs: Path) -> dict:
    metadata, cohorts, flags = registry._audit(outputs)
    hashes = metadata["sha256"].copy()
    directory = outputs / "alkaliprotein" / registry.MAIN
    manifest = json.loads((directory / "manifest.json").read_text())
    raw = registry._unique(
        registry._table(directory, manifest, "observations.csv"), "observation_id"
    )
    local = cohorts["local"]
    dated = {k: r.year for k, r in local.items() if r.year is not None}
    expanded = _citation_years(outputs, manifest, raw, dated, hashes)
    return {
        "structured": _screen(dated, local, raw, cohorts["legacy"]),
        "citation_sensitivity": _screen(expanded, local, raw, cohorts["legacy"]),
        "additional_year_evidence": {
            "publication_credits": sum(
                raw[k]["source_id"] in CREDITS for k in expanded.keys() - dated.keys()
            ),
            "reviewed_panels": sum(
                raw[k]["source_id"] in CITATIONS for k in expanded.keys() - dated.keys()
            ),
        },
        "external_after_exclusion": _external_screen(
            outputs, cohorts, flags, metadata["independence"]["after_group_exclusion"]
        ),
        "sha256": hashes,
        "scope": {
            "time": "Source publication years only, not registration, measurement or prediction "
            "lock dates. The sensitivity panel adds explicit attribution years and four "
            "reviewed local citations. Undated observations do not enter either side.",
            "cuts": "Cumulative earlier vs all later at each adjacent year boundary. Rows repeat "
            "across cuts. Isolation excludes shared study, source, family, evidence group, "
            "construct, parent, chain hash or declared duplicate link, including indirect "
            "links against any earlier dated row. "
            "Eligible matching requires candidates on both sides with identical task, "
            "unit and denominator. No temporal model evaluation was performed.",
            "external": "Match only explicit archived model-task codes. Coarse similarities do "
            "not establish comparable materials, denominators or protocols. DBC1 and "
            "DBC10 differ. Shared conditions do not imply the same aliquot.",
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path("outputs"))
    print(json.dumps(run_audit(parser.parse_args().outputs), indent=2, allow_nan=False))
