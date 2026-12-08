"""Source-verified observations added after the first alkali dataset release."""

from pathlib import Path
from typing import Iterator

from build_enzymes import CC_BY, INITIAL, _chain, _pmacy, _rights, _row


INPUT = Path("datasets/alkaliprotein/build_enzymes_increment.py")


def _digitized(x, y, axis_zero, axis_hundred, tolerance, figure, figure_sha256):
    center = round(max(0, 100 * (axis_zero - y) / (axis_zero - axis_hundred)), 1)
    return {
        "lower": round(max(0, center - tolerance), 1),
        "upper": round(center + tolerance, 1),
        "digitized_center": center,
        "digitization_tolerance_pct_points": tolerance,
        "interval_basis": "figure_reading_interval",
        "source_evidence_type": "digitized_marker",
        "source_x_pixel": x,
        "source_y_pixel": y,
        "axis_zero_y_pixel": axis_zero,
        "axis_hundred_y_pixel": axis_hundred,
        "source_figure_url": figure,
        "source_figure_sha256": figure_sha256,
    }


def _manb():
    study = "10.1186/1475-2859-9-20"
    article = f"https://link.springer.com/article/{study}"
    figure = (
        "https://media.springernature.com/full/springer-static/image/art%3A10.1186%2F1475-2859-9-20/"
        "MediaObjects/12934_2010_Article_410_Fig4_HTML.jpg"
    )
    figure_hash = "27805c0275cc19ef9da9e1da8e8c7f59c24ca160b74d2dfe3717fef824a5e21c"
    precursor = (
        "MKKNIVCSIFALLLAFAVSQPSYAHTVSPVNPNAQPTTKAVMNWLAHLPNRTESRVMSGA"
        "FGGYSLDTFSTAEADRIKQATGQLPAIYGCDYARGWLEPEKIADTIDYSCNRDLIAYWKS"
        "GGIPQISMHLANPAFTSGHYKTQISNSQYERILDSSTPEGKRLEAMLSKIADGLQELENE"
        "GVPVLFRPLHEMNGEWFWWGLTQYNQKDSERISLYKQLYVKIYDYMTKTRGLDHLLWVYA"
        "PDANRDFKTDFYPGASYVDIVGLDAYFDDPYAIDGYEELTSLNKPFAFTEVGPQTTNGGL"
        "DYARFIHAIKEKYPKTTYFLAWNDEWSPAVNKGADTLYLHPWTLNKGEIWDGDSLTPVVE"
    )
    # The follow-up crystallography paper records coding bases 70–1080.
    # The translated core omits both the expression junction and the His tag.
    assert len(precursor) == 360
    reference = _chain(
        precursor[23:], "reference_core", reference_accession="Q65MP4",
        sequence_locator="https://www.uniprot.org/uniprotkb/Q65MP4/entry",
        reference_residues="24–360", sequence_provenance="AAU22321.2 / Q65MP4 v1; cloned core bases 70–1080",
    )
    phosphate = "50 mM potassium phosphate"
    glycine = "50 mM glycine"
    for duration, panel, zero_y, hundred_y, readings in (
        (0.5, "4B", 234, 73, (
            (8, phosphate, 654, 99), (9, phosphate, 686, 91), (9, glycine, 686, 110),
            (10, glycine, 717, 70), (11, glycine, 749, 73), (12, glycine, 781, 97),
        )),
        (24, "4C", 233, 72, (
            (8, phosphate, 1059, 91), (9, phosphate, 1091, 90), (9, glycine, 1091, 65),
            (10, glycine, 1123, 231), (11, glycine, 1155, 232), (12, glycine, 1187, 232),
        )),
    ):
        for ph, buffer, x, y in readings:
            series = "kpp" if buffer == phosphate else "glycine"
            yield _row(
                study, article + "/figures/4", f"Figure {panel}, pH {ph}, {buffer}; Methods",
                study, "GH26", f"manb-dsm13-{series}-ph{ph}-{duration}h",
                "enzyme_relative_activity_after_alkali_heat",
                INPUT, domain="enzyme", evidence_role="auxiliary", label_kind="interval", unit="percent",
                construct_name="ManB DSM13 periplasmic recombinant preparation",
                parent_id="manb_dsm13", batch_id="manb_figure4",
                sequence_status="reference_only", chains=[reference],
                candidate_status="purified_terminal_processing_and_normalization_pending",
                measurement={
                    **_digitized(x, y, zero_y, hundred_y, 3, figure, figure_hash),
                    "denominator": None,
                },
                exposure={
                    "ph": ph, "temperature_c": 50, "duration_h": duration,
                    "buffer": buffer, "challenge_type": "buffered_alkali_heat",
                },
                readout={
                    "ph": 6, "temperature_c": 50, "duration_min": 5, "buffer": "50 mM sodium citrate",
                    "substrate": "locust bean gum", "assay": "DNS reducing-end activity",
                },
                construct_metadata={
                    "organism": "Bacillus licheniformis", "strain": "DSM 13",
                    "organism_reference": "https://www.dsmz.de/collection/catalogue/details/culture/DSM-13",
                    "construct_evidence": "https://pubmed.ncbi.nlm.nih.gov/21301089/",
                    "sequence_terms": "https://www.uniprot.org/help/license",
                },
                notes="The two incubation durations share the purified preparation. Readout normalization and residual tag junctions are unresolved.",
                redistribution="reviewed", terms_url="https://creativecommons.org/licenses/by/2.0/",
                rights_basis="Attributed CC BY 2.0 plot digitization and CC BY 4.0 UniProt reference core.",
            )


def _pmacy_supplemental():
    existing = next(
        row for row in _pmacy()
        if row["exposure"]["ph"] == 10 and row["exposure"]["duration_h"] == 24
    )
    figure_hash = existing["measurement"]["source_figure_sha256"]
    figure = existing["measurement"]["source_figure_url"]
    yield {
        **existing,
        "local_id": "pmacy-ntag-ph9-24h",
        "input_path": str(INPUT),
        "source_locator": "Figure 3B, pH 9 open diamond, 24 h sodium-borate exposure",
        "measurement": {
            **_digitized(1463, 203, 528.5, 116.5, 2, figure, figure_hash),
            "denominator": INITIAL, "assay_replicates_reported": 3,
        },
        "exposure": {**existing["exposure"], "ph": 9},
        "notes": "Package digitization agrees with the publisher PNG. Marker center is below the paper's summarized 80% lower bound, which overlaps the reading tolerance.",
    }


def _pectate_lyases():
    study = "10.1186/1472-6750-14-18"
    for temperature, percent in ((45, 76.1), (50, 46.5)):
        yield _row(
            study, f"https://link.springer.com/article/{study}",
            "Results, Protein stability, Figure 6B; Methods, Stability measurement",
            study, "PL1", f"peln-ph9.8-{temperature}c-12h",
            "enzyme_residual_activity_after_alkali_heat", INPUT,
            domain="enzyme", evidence_role="candidate", label_kind="point", unit="percent",
            construct_name="PelN", parent_id="peln_paenibacillus_0602", batch_id="peln_figure6b",
            sequence_status="unknown", chains=[], candidate_status="purified_terminal_processing_pending",
            measurement={"value": percent, "denominator": INITIAL, "assay_replicates_reported": 4},
            exposure={
                "ph": 9.8, "temperature_c": temperature, "duration_h": 12,
                "buffer": "50 mM glycine–NaOH", "challenge_type": "buffered_alkali_heat",
            },
            readout={
                "ph": 9.8, "temperature_c": 45, "duration_min": 15,
                "buffer": "50 mM glycine–NaOH", "substrate": "polygalacturonic acid", "assay": "Absorbance at 235 nm",
            },
            construct_metadata={
                "organism": "Paenibacillus sp. 0602", "sample_origin": "Bohai Gulf alkaline soil",
                "reference_accession": "AGM38211.1", "reference_uniprot": "W8CR80",
                "sequence_locator": "https://www.ncbi.nlm.nih.gov/nuccore/KC351190.1",
                "reference_structure": "https://www.rcsb.org/structure/5GT5",
            },
            **_rights(factual_only=True),
        )
    study = "10.1007/s10295-012-1085-1"
    yield _row(
        study, "https://academic.oup.com/jimb/article/39/6/909/5994499",
        "Results, Enzymatic properties of purified r-PL-STR, Figure 2B",
        study, "pectate_lyase_PF00544", "pl-str-ph12-37c-1h",
        "enzyme_relative_activity_denominator_unresolved", INPUT,
        domain="enzyme", evidence_role="candidate", label_kind="point", unit="percent",
        construct_name="r-PL-STR", parent_id="pl_str_streptomyces_s27", batch_id="pl-str_figure2b",
        sequence_status="unknown", chains=[], candidate_status="purified_terminal_processing_and_normalization_pending",
        measurement={"value": 58, "denominator": None, "assay_replicates_reported": 3},
        exposure={
            "ph": 12, "temperature_c": 37, "duration_h": 1,
            "challenge_type": "buffered_ph_preincubation",
        },
        readout={
            "ph": 10, "temperature_c": 60, "duration_min": 30,
            "buffer": "100 mM glycine–NaOH", "substrate": "polygalacturonic acid",
        },
        construct_metadata={
            "organism": "Streptomyces sp. S27",
            "sequence_locator": "https://www.ncbi.nlm.nih.gov/nuccore/JN969071",
        },
        **_rights(factual_only=True),
    )


def _machi1():
    study = "10.3390/md22060287"
    article = "https://www.mdpi.com/1660-3397/22/6/287"
    figure = (
        "https://mdpi-res.com/marinedrugs/marinedrugs-22-00287/"
        "article_deploy/html/images/marinedrugs-22-00287-g003.png"
    )
    figure_hash = "1ad236287ec0c30aeb942b0af8d22b36b5aa51cd3d4c359950208a4f43dd1abf"
    for ph, buffer, x, y in (
        (8, "Tris–HCl", 3428, 1838),
        (9, "Tris–HCl", 3641, 1868),
        (10, "glycine–NaOH", 3855, 1930),
    ):
        yield _row(
            study, article, f"Figure 3D, pH {ph}; Methods §§3.5–3.6",
            study, "GH18", f"machi1-ph{ph}-4c-1h",
            "enzyme_relative_activity_denominator_unresolved", INPUT,
            domain="enzyme", evidence_role="candidate", label_kind="interval", unit="percent",
            construct_name="MaChi1", parent_id="machi1_micromonospora_aurantiaca", batch_id="machi1_figure3d",
            sequence_status="unknown", chains=[], candidate_status="purified_terminal_processing_and_normalization_pending",
            measurement={**_digitized(x, y, 2925.5, 1816.5, 2, figure, figure_hash), "denominator": None},
            exposure={
                "ph": ph, "temperature_c": 4, "duration_h": 1,
                "buffer": buffer, "challenge_type": "buffered_ph_preincubation",
            },
            readout={
                "ph": 7, "temperature_c": 50, "duration_min": 30, "buffer": "50 mM phosphate",
                "substrate": "colloidal chitin", "assay": "DNS reducing-end activity",
            },
            construct_metadata={
                "organism": "Micromonospora aurantiaca",
                "organism_reference": "https://lpsn.dsmz.de/species/micromonospora-aurantiaca",
            },
            **_rights(CC_BY),
        )


def iter_enzymes_increment(root: Path) -> Iterator[dict]:
    """Yield independently corroborated observations absent from the first release."""
    yield from _manb()
    yield from _pmacy_supplemental()
    yield from _pectate_lyases()
    yield from _machi1()
