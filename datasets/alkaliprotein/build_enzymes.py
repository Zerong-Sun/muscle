"""Normalize published industrial enzyme and reference-protein observations."""

import csv
import json
from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from typing import Iterator

OUTPUTS = Path("outputs/alkali-next")
DIRECT = Path("outputs/alkali-db-v0.3/inputs/direct")
INITIAL = "same_construct_untreated"
CC_BY = "https://creativecommons.org/licenses/by/4.0/"
UNIPROT_TERMS = "https://www.uniprot.org/help/license"
PDB_TERMS = "https://www.rcsb.org/pages/policies"


@dataclass(frozen=True)
class Panel:
    path: str
    denominator: str | None = INITIAL
    role: str = "direct"
    challenge: str = "buffered_ph_preincubation"
    source_id: str | None = None
    terms_url: str | None = None


RESIDUAL = "enzyme-residual-benchmark/sources/"
FAMILIES = "enzyme-family-validation/sources/"
INDEPENDENT = "enzyme-independent-validation/sources/"
PANELS = (
    Panel(RESIDUAL + "direct/cn103045624a_xyng1_points_and_interval.csv", source_id="CN103045624A"),
    Panel(RESIDUAL + "direct/liu2015_xylanase_intervals.csv", source_id="liu2015_xyng1"),
    Panel(RESIDUAL + "direct/zheng2014_xyng1_intervals.csv", source_id="zheng2014_xyng1"),
    Panel(RESIDUAL + "direct/li2022_pensub_thresholds.csv"),
    Panel(RESIDUAL + "direct/you2019_xyle_intervals.csv", None, "conflict"),
    Panel(RESIDUAL + "literature/bai2016_xyn11alc.csv", terms_url=CC_BY),
    Panel(RESIDUAL + "literature/li2020_cellulomonas.csv", None, "auxiliary", terms_url=CC_BY),
    Panel(RESIDUAL + "literature/zhu2023_xyna.csv", terms_url=CC_BY),
    Panel(RESIDUAL + "literature/joint-stress/prabmark2022_ctcel6a.csv", challenge="buffered_alkali_heat"),
    Panel(RESIDUAL + "other/amylase-anoxybacillus-2012-ph-residual.csv", challenge="buffered_alkali_heat"),
    Panel(RESIDUAL + "other/amylase-nfamy13b-published.csv", terms_url=CC_BY),
    Panel(RESIDUAL + "other/amylase-amyk-2013-ph-relative.csv", None, "auxiliary", terms_url=CC_BY),
    Panel(RESIDUAL + "other/amylase-amyk-2012-ordinal-catalog.csv", "own_maximum_across_challenge_ph", "auxiliary"),
    Panel(FAMILIES + "followup/admitted-amy-k38-joint.csv", challenge="buffered_alkali_heat"),
    Panel(FAMILIES + "glcdh-iwg3/admitted-baik2005-glcdh.csv"),
    Panel(FAMILIES + "manual/admitted-cunningham1987-bpn.csv", source_id="US5700676"),
    Panel(FAMILIES + "other/admitted-yamagata2002-subtilisins.csv"),
    Panel(INDEPENDENT + "starch/admitted-hagihara2001-amyk38.csv"),
    Panel(INDEPENDENT + "fibre/relative-li2009-xynas27.csv", None, "auxiliary"),
    Panel(INDEPENDENT + "lipase/relative-ishak2019-t1.csv", None, "auxiliary", terms_url=CC_BY),
    Panel(INDEPENDENT + "lipase/relative-jaito2025-nal.csv", "own_maximum_across_challenge_ph", "auxiliary"),
    Panel(INDEPENDENT + "starch/relative-zhao2011-gh5.csv", None, "auxiliary", terms_url=CC_BY),
    Panel(INDEPENDENT + "fibre/candidate-gh10-panels.csv", None, "candidate"),
    Panel(INDEPENDENT + "lipase/candidate-eggert2000-lipb.csv", None, "candidate"),
    Panel(FAMILIES + "starch/candidate-matsuzaki-tabgli.csv", None, "candidate"),
    Panel(FAMILIES + "starch/candidate-zhou-bacpela.csv", None, "candidate", terms_url=CC_BY),
)
# The historical An76 panel is excluded because its source species is
# opportunistic. Amy707 and XynR are imported separately from their primary tables.


def _csv(root: Path, path: Path) -> Iterator[dict]:
    with (root / path).open(newline="", encoding="utf-8-sig") as handle:
        yield from csv.DictReader(handle)


def _number(value):
    return float(value) if value not in (None, "") else None


def _hours(minutes):
    return float(minutes) / 60 if minutes not in (None, "") else None


def _fasta(root: Path, path: Path) -> dict:
    sequences = {}
    for record in (root / path).read_text(encoding="utf-8").split(">")[1:]:
        header, *lines = record.splitlines()
        sequences[header.split()[0]] = "".join(lines)
    return sequences


def _chain(sequence, role, copy_number=None, **provenance):
    return {"sequence": sequence, "chain_role": role, "copy_number": copy_number, **provenance}


def _family(family):
    if family == "alpha_amylase":
        return "GH13"
    return family.split("_", 1)[0] if family.startswith("GH") else family


def _endpoint(challenge, denominator):
    if challenge == "detergent_storage":
        return "enzyme_residual_activity_detergent_cold_control"
    if challenge == "buffered_alkali_heat":
        return (
            "enzyme_residual_activity_after_alkali_heat"
            if denominator == INITIAL
            else "enzyme_relative_activity_after_alkali_heat"
        )
    if denominator == INITIAL:
        return "enzyme_residual_activity_after_alkali"
    if denominator == "own_maximum_across_challenge_ph":
        return "enzyme_relative_activity_challenge_max_normalized"
    return "enzyme_relative_activity_denominator_unresolved"


def _label(point, lower, upper, evidence_type):
    point, lower, upper = map(_number, (point, lower, upper))
    if lower is not None and upper is not None and lower != upper:
        return "interval", {"lower": lower, "upper": upper, "reported_or_digitized_center": point}
    if point is not None or (lower is not None and lower == upper):
        return "point", {"value": point if point is not None else lower}
    if lower is not None:
        return "right_censored", {
            "lower": lower,
            "lower_inclusive": "open" not in evidence_type and evidence_type != "reported_lower_bound",
        }
    if upper is not None:
        return "left_censored", {"upper": upper, "upper_inclusive": "open" not in evidence_type}
    return "qualitative", {"reported_description": evidence_type}


def _rights(terms_url=None, factual_only=False):
    if terms_url == CC_BY:
        return {
            "redistribution": "reviewed", "terms_url": CC_BY,
            "rights_basis": "Source article authorizes attributed adaptation; normalized factual data and citations only.",
        }
    if factual_only:
        return {
            "redistribution": "reviewed",
            "rights_basis": "Restructured public observation facts with pinpoint citation; source pages, images, and sequence listings excluded.",
        }
    return {"redistribution": "unresolved"}


def _row(source_id, source_url, source_locator, study_id, family_id, local_id, task_id, path, **fields):
    return {
        "source_id": source_id,
        "source_url": source_url,
        "source_locator": source_locator,
        "study_id": study_id,
        "family_id": family_id,
        "local_id": local_id,
        "task_id": task_id,
        "input_path": str(path),
        **fields,
    }


def _standard_panels(root):
    statuses = {
        "verified_full_chain": "verified_complete",
        "disclosed_expression_chain": "verified_complete",
        "reconstructed_expression_chain": "verified_reconstructed",
        "mature_core_verified": "reference_only",
        "candidate_unverified_mature_core": "reference_only",
        "unresolved": "unknown",
    }
    for panel in PANELS:
        path = OUTPUTS / panel.path
        for row in _csv(root, path):
            source = panel.source_id or row["study_id"]
            family = _family(row["enzyme_family"])
            point = row["retention_point_pct"]
            lower = row["retention_lower_pct"]
            upper = row["retention_upper_pct"]
            evidence_type = row["evidence_type"]
            kind, measurement = _label(point, lower, upper, evidence_type)
            # For printed table values, an equal endpoint or explicit printed
            # point is quantitative. Bounds from a digitized plot remain bounds.
            measurement.update({
                "denominator": row.get("baseline_basis") or panel.denominator,
                "pre": _number(row.get("baseline_value")),
                "post": _number(row.get("post_value")),
                "pre_unit": row.get("baseline_unit") or None,
                "post_unit": row.get("post_unit") or None,
                "source_evidence_type": evidence_type,
            })
            if kind == "interval":
                if "conflict" in evidence_type or "bounded_summary" in evidence_type:
                    measurement["interval_basis"] = "source_disagreement_or_bounded_description"
                elif source == "10.1128/AEM.71.6.3285-3293.2005":
                    measurement["interval_basis"] = "transcription_uncertainty_plus_reproduced_sem_envelope"
                else:
                    measurement["interval_basis"] = "figure_reading_interval"
            seq_status = statuses[row["sequence_status"]]
            sequence = row["sequence"]
            chains = []
            if sequence:
                chains = [_chain(sequence, "assayed_enzyme" if seq_status.startswith("verified") else "reference_core",
                                 sequence_provenance=row.get("sequence_provenance") or None)]
            role = panel.role
            if "conflict" in evidence_type or "bounded_summary" in evidence_type:
                role = "conflict"
            if role == "direct" and seq_status in {"unknown", "reference_only"}:
                role = "candidate"
            # Link alternate publications to the same historical study group,
            # while keeping a distinct source_id and citation for each record.
            task = _endpoint(panel.challenge, measurement["denominator"])
            if kind == "qualitative":
                task = "enzyme_ph_stability_qualitative"
            yield _row(
                source, row["source_url"], row["locator"], row["study_id"], family,
                row["measurement_id"], task, path,
                domain="enzyme", evidence_role=role, label_kind=kind,
                unit="qualitative" if kind == "qualitative" else "percent",
                construct_name=row["construct_id"], parent_id=row["lineage_id"],
                sequence_status=seq_status, chains=chains, measurement=measurement,
                exposure={
                    "ph": _number(row["exposure_ph"]), "temperature_c": _number(row["exposure_temperature_c"]),
                    "duration_h": _number(row["exposure_h"]), "buffer": row.get("exposure_buffer") or None,
                    "challenge_type": panel.challenge,
                },
                readout={"protocol": row["readout_protocol"]},
                construct_metadata={"source_sequence_status": row["sequence_status"]},
                batch_id=row["panel_id"], notes=row["notes"],
                **_rights(panel.terms_url),
            )


def _patent_observations(root):
    names = (
        "CA2308119A1_alpha_amylase.csv",
        "US20210130743A1_mannanase.csv",
        "US20210189363A1_alpha_amylase.csv",
    )
    for name in names:
        path = DIRECT / name
        for row in _csv(root, path):
            matrix = row["challenge_matrix_type"]
            detergent = matrix == "detergent_storage"
            verified = row["sequence_status"] == "exact"
            sequence = row["sequence"]
            locator = row.get("sequence_locator") or None
            chains = [_chain(sequence, "assayed_enzyme", sequence_provenance=locator)] if verified else []
            denominator = (
                "parallel_same_duration_4c_control" if detergent else INITIAL
            )
            task = _endpoint(matrix, denominator)
            hold = row["hold_reason"]
            role = "direct" if verified else "candidate"
            if "repeated_construct_condition" in hold:
                role = "conflict"
            # A point is one printed source row. Repeated labels with differing
            # values remain conflicts until replicate provenance is confirmed.
            yield _row(
                row["source_id"], row["source_url"], row["source_locator"], row["source_family"],
                "GH5" if detergent else "GH13", row["source_row_id"], task, path,
                domain="enzyme", evidence_role=role, label_kind="point", unit="percent",
                construct_name=row["construct_label"], parent_id=row["source_family"],
                sequence_status="verified_complete" if verified else "unknown", chains=chains,
                candidate_status=hold if hold != "none" else None,
                exposure={
                    "ph": _number(row["challenge_pH"]), "temperature_c": _number(row["temperature_c"]),
                    "duration_h": _number(row["exposure_h"]), "matrix": row["challenge_matrix"],
                    "challenge_type": matrix,
                },
                readout={"comparator_temperature_c": _number(row["comparator_temperature_c"])},
                measurement={
                    "value": _number(row["reported_retention_pct"]), "denominator": denominator,
                    "pre": _number(row["pre_value"]), "post": _number(row["post_value"]),
                    "source_reported_hif_separate_derived_metric": _number(row["reported_hif"]),
                },
                notes=hold if hold != "none" else None,
                construct_metadata={
                    "source_construct_id": row["construct_id"], "source_construct_status": row["construct_status"],
                    "sequence_provenance": locator, "ec_number": row["ec_number"],
                },
                **_rights(factual_only=not verified),
            )


def _xynr(root):
    directory = OUTPUTS / "training-atlas/new-literature"
    path = directory / "reported-residual-activity.csv"
    sequences = _fasta(root, directory / "xynr-deposited-chains.fasta")
    by_sha = {sha256(seq.encode()).hexdigest(): seq for seq in sequences.values()}
    for row in _csv(root, path):
        has_sequence = bool(row["sequence_sha256"])
        seq = by_sha[row["sequence_sha256"]] if has_sequence else None
        chain = _chain(seq, "assayed_enzyme", sequence_provenance=row["sequence_locator"]) if seq else None
        figure_source = "10.1038/s41598-024-57819-z"
        yield _row(
            figure_source, row["source_url"], row["locator"], figure_source, "GH10",
            f'{row["assay_key"]}:{row["construct_id"]}', "enzyme_residual_activity_after_alkali", path,
            domain="enzyme", evidence_role="direct" if chain else "candidate",
            label_kind="point", unit="percent", construct_name=row["construct_id"],
            parent_id="xynr", batch_id=row["assay_key"],
            sequence_status="verified_complete" if chain else "unknown",
            chains=[chain] if chain else [], measurement={
                "value": _number(row["reported_retention_pct"]), "denominator": INITIAL,
                "detection_limit": None,
            },
            exposure={
                "ph": _number(row["ph_exposure"]), "temperature_c": _number(row["exposure_temperature_c"]),
                "duration_h": _number(row["exposure_h"]), "buffer": row["preincubation_buffer"],
                "calcium_added_mm": _number(row["calcium_added_mm"]), "challenge_type": "buffered_ph_preincubation",
            },
            readout={
                "ph": _number(row["readout_ph"]), "temperature_c": _number(row["readout_temperature_c"]),
                "substrate": row["readout_substrate"],
            },
            notes=row["flags"], redistribution="reviewed", terms_url=PDB_TERMS,
            rights_basis="Published observation facts and experimentally deposited PDB chains under archive CC0; sources attributed.",
        )


def _registered_references(root):
    directory = OUTPUTS / "whole-sequence"
    path = directory / "registered_assays.csv"
    chains = defaultdict(list)
    for row in _csv(root, directory / "reference_chains.csv"):
        key = row["study_id"], row["material_label"]
        copies = int(row["chain_copies"]) if row["chain_copies"] else None
        chains[key].append(_chain(
            row["sequence"], row["chain_role"], copies,
            sequence_provenance=row["sequence_evidence"], sequence_locator=row["sequence_source_url"],
            reference_accession=row["reference_accession"], reference_residues=row["reference_residues"],
        ))
    families = {
        "Bovine albumin": "serum_albumin", "Alpha-chymotrypsin A": "S1_serine_protease",
        "Trypsinogen": "S1_serine_protease", "Insulin": "insulin", "Papain": "C1_cysteine_protease",
        "Pepsin": "A1_aspartic_protease", "Ribonuclease A": "ribonuclease_A",
        "GFPcon": "GFP", "GFP14R": "GFP",
        "eculizumab originator": "therapeutic_IgG", "eculizumab biosimilar": "therapeutic_IgG",
    }
    for row in _csv(root, path):
        study, name = row["study_id"], row["material_label"]
        reference = chains[study, name]
        is_kinetic_rate = study == "10.1042/bj1890507"
        is_gfp = families[name] == "GFP"
        duration = _hours(row["exposure_min"])
        rights = _rights(CC_BY) if is_gfp else _rights(factual_only=not reference)
        if is_kinetic_rate:
            rights = {
                "redistribution": "reviewed", "terms_url": UNIPROT_TERMS,
                "rights_basis": "Individually cited printed kinetic values joined to attributed UniProt reference sequences under CC BY 4.0.",
            }
        yield _row(
            study, row["source_url"], row["source_locator"], study, families[name],
            f'{name}:{row["endpoint"]}', row["endpoint"], path,
            domain="reference_protein", evidence_role="auxiliary", label_kind="point",
            unit=row["response_unit"], construct_name=name, parent_id=families[name],
            sequence_status="reference_only" if reference else "unknown", chains=reference,
            measurement={
                "value": _number(row["result_value"]), "denominator": None if is_kinetic_rate else row["baseline_kind"],
                "pre": _number(row["control_value"]), "post": None if is_kinetic_rate or is_gfp else _number(row["result_value"]),
                "pre_sd": _number(row["control_sd"]), "post_sd": _number(row["result_sd"]),
                "kinetic_fit_window_h": duration if is_kinetic_rate else None,
            },
            exposure={
                "ph": _number(row["exposure_ph"]), "alkali": "NaOH" if is_kinetic_rate else None,
                "alkali_molar": _number(row["naoh_m"]), "temperature_c": _number(row["temperature_c"]),
                "duration_h": None if is_kinetic_rate else duration, "buffer": row["exposure_buffer"],
                "challenge_type": "buffered_alkali_heat" if is_gfp else "alkaline_stress",
            },
            readout={"assay": row["assay"]},
            notes=row["notes"], construct_metadata={"source_sequence_status": row["assayed_construct_status"]},
            **rights,
        )


def _yeast(root):
    directory = OUTPUTS / "whole-sequence/yeast-ruiz-2021"
    path = directory / "protein_profiles.csv"
    sequences = _fasta(root, directory / "reference_sequences.fasta")
    sources = json.loads((root / directory / "reference_sources.json").read_text(encoding="utf-8"))
    for row in _csv(root, path):
        accession = row["reference_accession"]
        seq = sequences[f'{accession}|{row["protein"]}|{row["orf"]}']
        if sha256(seq.encode()).hexdigest() != sources[accession]["sequence_sha256"]:
            raise ValueError(f"Yeast UniProt sequence hash mismatch for {accession}")
        yield _row(
            row["study_id"], row["source_url"], f'{row["source_figure"]}, PDF p. {row["pdf_page"]}',
            row["study_id"], f'yeast_{row["protein"]}',
            f'{accession}:{row["biological_replicate"]}:{row["x_pixel"]}',
            "lysate_soluble_tmt_relative_abundance_after_heat_ph", path,
            domain="reference_protein", evidence_role="auxiliary", label_kind="interval",
            unit="relative_signal", construct_name=row["protein"], sequence_status="reference_only",
            batch_id=f'{accession}:{row["biological_replicate"]}',
            chains=[_chain(
                seq, "reference_strain_protein", sequence_locator=sources[accession]["url"],
                reference_accession=accession, reference_strain="S. cerevisiae S288C",
            )],
            measurement={
                "lower": _number(row["trace_lower"]), "upper": _number(row["trace_upper"]),
                "denominator": row["normalization"], "digitized_center": _number(row["normalized_intensity"]),
                "interval_basis": "figure_reading_interval", "trace_quality": row["trace_quality"],
                "source_x_pixel": int(row["x_pixel"]), "source_y_pixel": int(row["y_pixel"]),
                "source_image": row["source_image"],
            },
            exposure={
                "ph": _number(row["exposure_ph"]), "temperature_c": _number(row["challenge_c"]),
                "duration_h": _hours(row["challenge_min"]), "challenge_type": "lysate_heat_ph",
                "ph_source": row["ph_source"], "ph_plot_margin": _number(row["ph_plot_reading_margin"]),
            },
            protocol_steps=[
                {"order": 1, "step": "preheat", "temperature_c": _number(row["preheat_c"]),
                 "duration_h": _hours(row["preheat_min"])},
                {"order": 2, "step": "heat_challenge", "temperature_c": _number(row["challenge_c"]),
                 "duration_h": _hours(row["challenge_min"])},
            ],
            readout={"assay": row["assay"], "series_type": row["series_type"]},
            construct_metadata={"assayed_strain": row["strain"], "sample_matrix": "cell_lysate"},
            notes="Graph reading of a protein aggregate trace; underlying TMT channel values unavailable.",
            redistribution="unresolved", terms_url=UNIPROT_TERMS,
            rights_basis="Reference sequence terms reviewed. Permission for public redistribution of thesis figure digitization unresolved.",
        )


def _pmacy():
    """Transcribe the 1 h and 24 h alkaline series from Haeger et al."""
    study = "10.1007/s00253-023-12868-8"
    article = f"https://link.springer.com/article/{study}"
    supplement = (
        "https://static-content.springer.com/esm/art:10.1007%2Fs00253-023-12868-8/"
        "MediaObjects/253_2023_12868_MOESM1_ESM.pdf#page=2"
    )
    figure = (
        "https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs00253-023-12868-8/"
        "MediaObjects/253_2023_12868_Fig3_HTML.png"
    )
    sequence = (
        "MWSHPQFEKSGMLSLVLPGLSQAQSTLPPAPPAKPVLFTNFRLFDGKSMTLRDGLYMVVEGNSISQLG"
        "QGQPASVEGKTLVDCGGKVMMPGLIDMHWHALLAALPIQVILQSDIAFVHLAASAEAERTLLRGFTTI"
        "RDAGGPSFALKQAIDSGMISGPRIYPSGAMITTTGGHGDFRPLTDLPRTSSQVTQGERDGGFAIADTE"
        "DEMRVRVREQFIQGATQIKLVGSGGVSTPRSPLDMLTFTEKQLRAAVETAADWGTYVLSHAYTPEAVQ"
        "RSVAAGAQCIEHGHLMDDKTAALMAKNGTWLSTQPFISEEDVGPLAPQSREKFLEVVAGTDNAFRLAR"
        "KHGIKVAFGTDLLFSQAIATRQGTMLTHMKRWYSPAEALGMATGTNGQLLALTGKRNPYPRRLGVLEE"
        "GAYADLLLVDGNPLENLDLIANPEQNLRIVMKDGKFYKNTLKA"
    )
    assert len(sequence) == 451
    chain = _chain(
        sequence, "assayed_enzyme", sequence_locator=supplement,
        sequence_provenance="Published PmAcy NTag construct; supplement also reports intact MALDI-TOF measurement.",
    )
    # The article gives an exact value at pH 12 after 24 h. The related
    # patent gives the pH 13 value and confirms it is the same NTag protocol.
    # The other six points are marker centers read from the original PNG.
    observations = (
        (10, 1, (1539, 126), None),
        (11, 1, (1615, 127), None),
        (12, 1, (1691, 153), None),
        (13, 1, (1767, 169), None),
        (10, 24, (1539, 211), None),
        (11, 24, (1615, 153), None),
        (12, 24, None, 92),
        (13, 24, None, 30),
    )
    for ph, duration, pixels, printed in observations:
        source_id = study
        source_url = article + "/figures/3"
        locator = "Figure 3B; alkaline borate series"
        role = "direct"
        note = None
        if printed is not None:
            label_kind = "point"
            measurement = {"value": printed, "source_evidence_type": "author_reported_point"}
            if ph == 13:
                source_id = "WO2024246100A1"
                source_url = "https://patents.google.com/patent/WO2024246100A1/en"
                locator = "Description, pH stability results and Fig. 2; same panel as Haeger et al. Fig. 3B"
            else:
                locator = "Results, Biochemical characterization; pH 12 result for Figure 3B"
        else:
            label_kind = "interval"
            x, y = pixels
            # Axis centers on the original 1780×653 figure. The interval is
            # manual transcription tolerance, independent of assay replicates.
            center = round(100 * (529 - y) / (529 - 117), 1)
            measurement = {
                "lower": round(center - 2, 1), "upper": round(center + 2, 1),
                "digitized_center": center, "interval_basis": "figure_reading_interval",
                "source_evidence_type": "digitized_marker",
                "source_x_pixel": x, "source_y_pixel": y, "source_figure_url": figure,
                "source_figure_sha256": "119b2f2d4a6aad7c2e67afb93fe05b213de2ba952ee0de1e8f74c9b96f8cda7a",
            }
            if ph == 10 and duration == 24:
                role = "conflict"
                note = "Plotted value is below 80%; article text summarizes retention above 80% across pH 4–12."
        path = Path("datasets/alkaliprotein/build_enzymes.py")
        yield _row(
            source_id, source_url, locator, study, "aminoacylase",
            f"pmacy-ntag-ph{ph}-{duration}h", "enzyme_residual_activity_after_alkali", path,
            domain="enzyme", evidence_role=role, label_kind=label_kind, unit="percent",
            construct_name="PmAcy NTag", parent_id="pmacy_dsm100849",
            batch_id="pmacy_figure3b", sequence_status="verified_complete", chains=[chain],
            measurement={**measurement, "denominator": INITIAL, "assay_replicates_reported": 3},
            exposure={
                "ph": ph, "temperature_c": 30, "duration_h": duration,
                "buffer": "100 mM sodium borate", "challenge_type": "buffered_ph_preincubation",
            },
            readout={
                "ph": 9, "temperature_c": 30, "buffer": "200 mM sodium borate",
                "substrate": "N-lauroyl-L-alanine",
            },
            construct_metadata={
                "organism": "Paraburkholderia monticola", "strain": "DSM 100849",
                "organism_reference": "https://www.dsmz.de/collection/catalogue/details/culture/DSM-100849",
            },
            notes=note, **_rights(CC_BY),
        )


def iter_enzymes(root: Path) -> Iterator[dict]:
    """Yield source-grain records for industrial enzymes and reference proteins."""
    yield from _patent_observations(root)
    yield from _standard_panels(root)
    yield from _xynr(root)
    yield from _registered_references(root)
    yield from _yeast(root)
    yield from _pmacy()
