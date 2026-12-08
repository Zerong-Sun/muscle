"""Import primary alkaline challenge observations for the food sweetener thaumatin I."""

from collections.abc import Iterator
from hashlib import sha256
from pathlib import Path

from build_enzymes import _chain, _rights, _row


THAUMATIN_ARTICLE = "10.1271/bbb.65.409"
THAUMATIN_STRUCTURE = "https://www.rcsb.org/structure/3ALD"
THAUMATIN_STRUCTURE_STUDY = "https://pmc.ncbi.nlm.nih.gov/articles/PMC3107134/"
PDB_TERMS = "https://creativecommons.org/publicdomain/zero/1.0/"
# The separate purified-plant thaumatin structure is an isoform reference for the tested material.
THAUMATIN_REFERENCE = (
    "ATFEIVNRCSYTVWAAASKGDAALDAGGRQLNSGESWTINVEPGTNGGKIWARTDCYFDDSGSGICKTGDCGGLLRCKR"
    "FGRPPTTLAEFSLNQYGKDYIDISNIKGFNVPMDFSPTTRGCRGVRCAADIVGQCPAKLKAPGGGCNDACTVFQTSEY"
    "CCTTGKCGPTEYSRFFKRLCPDAFSYVLDKPTTVTCPGSSNYRVTFCPTA"
)


def iter_family_increment(root: Path) -> Iterator[dict]:
    path = Path(__file__).resolve().relative_to(root.resolve())
    reference = _chain(
        THAUMATIN_REFERENCE, "reference_protein", None,
        sequence_source=THAUMATIN_STRUCTURE,
        sequence_locator="3ALD entity 1 chain A, mature residues 1–207",
        sequence_sha256=sha256(THAUMATIN_REFERENCE.encode("ascii")).hexdigest(),
        sequence_terms_url=PDB_TERMS,
        reference_only_reason="The separate structure study reports possible co-purified plant isoforms. "
        "The complete chain of the sensory-assay material was not directly confirmed.",
    )
    construct = {
        "organism": "Thaumatococcus daniellii",
        "material": "thaumatin I purified from a food-ingredient preparation",
        "source_purity_evidence": "one band each on native PAGE and SDS-PAGE",
        "sequence_reference_study": THAUMATIN_STRUCTURE_STUDY,
        "sequence_reference_issues": "Possible isoform heterogeneity at positions 46 and 63 in the separate "
        "plant structure study. That study also reassigned position 113 relative to earlier reports.",
    }
    for ph in (7.5, 8, 10):
        yield _row(
            THAUMATIN_ARTICLE, f"https://doi.org/{THAUMATIN_ARTICLE}",
            f"Table 1, pH {ph}, 0 and 0.25 h columns; Materials and Methods, pp. 409–410",
            THAUMATIN_ARTICLE, "thaumatin", f"thaumatin_i_ph{ph}_0.25h_sweetness_threshold",
            "reference_sweetness_threshold_after_alkali_heat", path,
            domain="reference_protein", unit="nM", label_kind="right_censored", evidence_role="candidate",
            sequence_status="reference_only", chains=[reference], construct_name="Purified plant thaumatin I",
            construct_metadata=construct,
            exposure={
                "ph": ph, "alkali": None, "alkali_molar": None, "temperature_c": 80,
                "duration_h": 0.25, "cycles": 1, "buffer": "sodium phosphate", "buffer_molar": 0.005,
                "ph_adjustment_reagents_reported": ["NaOH", "HCl"], "protein_concentration_um": 45,
            },
            protocol_steps=[{
                "step": "cool_after_heating", "medium": "water bath", "temperature_range_c": [15, 20],
                "duration_min": 15,
            }],
            readout={
                "method": "triangle test for absolute sweetness threshold", "ph": 7, "temperature": "room",
                "buffer": "sodium phosphate", "buffer_molar": 0.005, "panel_size": 1,
                "test_concentration_range_nm": [5, 500],
            },
            measurement={
                "lower": 500, "lower_inclusive": False, "pre": 50,
                "reported_qualifier": ">500 nM", "control": "unheated, same nominal exposure pH",
                "measurement_basis": "author-reported Table 1 threshold",
            },
            **{
                **_rights(factual_only=True),
                "rights_basis": "Pinpoint-cited numerical facts from Kaneko and Kitabatake (2001). "
                "The reference chain comes from the independently attributed CC0 wwPDB structure 3ALD.",
            },
        )
