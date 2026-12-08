"""Import in-buffer structural observations of the food sweetener monellin SP1."""

from collections.abc import Iterator
from hashlib import sha256
from pathlib import Path

from build_enzymes import _chain, _row


SP1_ASSAY_DOI = "10.1093/protein/2.8.571"
SP1_STRUCTURE_DOI = "10.2210/pdb1MOL/pdb"
SP1_CIF_URL = "https://files.rcsb.org/download/1MOL.cif"
SP1_CIF_SHA256 = "6f55936785a41be83f86653bdbe28cd3e1a99b135caf3d0e90a71dec76aea41c"
SP1_SEQUENCE_SHA256 = "468959f4568b4e29c5a3e84332bb9daa17a0f6d337e9fe425fc90179b75ceb53"
SP1_SEQUENCE = (
    "GEWEIIDIGPFTQNLGKFAVDEENKIGQYGRLTFNKVIRPCMKKTIYENEREIKGYEYQLYVYASDKLFRADISEDY"
    "KTRGRKLLRFNGPVPPP"
)


def iter_monellin_increment(root: Path) -> Iterator[dict]:
    path = Path(__file__).resolve().relative_to(root.resolve())
    if len(SP1_SEQUENCE) != 94 or sha256(SP1_SEQUENCE.encode("ascii")).hexdigest() != SP1_SEQUENCE_SHA256:
        raise ValueError("Monellin SP1 sequence differs from the reviewed 1MOL sequence")

    chain = _chain(
        SP1_SEQUENCE, "monellin", 1,
        sequence_source=f"https://doi.org/{SP1_STRUCTURE_DOI}",
        sequence_source_file=SP1_CIF_URL,
        sequence_source_sha256=SP1_CIF_SHA256,
        sequence_sha256=SP1_SEQUENCE_SHA256,
        sequence_locator="1MOL v1.3 polymer entity 1, chains A and B, residues 1–94",
        sequence_terms_url="https://creativecommons.org/publicdomain/zero/1.0/",
    )
    common = {
        "domain": "reference_protein", "construct_name": "Single-chain monellin SP1",
        "sequence_status": "verified_complete", "chains": [chain], "evidence_role": "auxiliary",
        "construct_metadata": {
            "organism": "Dioscoreophyllum cumminsii",
            "material": "purified recombinant single-chain monellin SP1",
            "chain_evidence": "The assay study sequenced the cloned coding region, reports a 94-residue SP1 "
            "chain in Fig. 4, and directly confirms removal of the initiator methionine by N-terminal sequencing. "
            "The later structure study deposits the matching 94-residue single-chain protein in 1MOL.",
            "structure_study_url": "https://doi.org/10.1006/jmbi.1993.1594",
        },
        "exposure": {
            "ph": 10, "alkali": None, "alkali_molar": None, "temperature_c": None, "duration_h": None,
            "cycles": None, "condition_role": "in_buffer_measurement_ph",
        },
        "redistribution": "reviewed",
        "rights_basis": "Two pinpoint-cited observation facts from Kim et al. (1989), with no source artwork "
        "or prose reproduced. Complete chain is independently attributed to the CC0 wwPDB entry 1MOL.",
    }
    source = (SP1_ASSAY_DOI, f"https://doi.org/{SP1_ASSAY_DOI}")
    study_family = (SP1_ASSAY_DOI, "monellin")

    yield _row(
        *source, "Results, Characterization of the new protein, p. 574 (SP1 at pH 10)",
        *study_family, "sp1_ph10_thermal_melting_midpoint", "reference_thermal_transition_at_alkaline_ph", path,
        **common, label_kind="point", unit="degC",
        readout={"method": "UV-monitored thermal melting", "wavelength_nm": 280, "ph": 10},
        measurement={"value": 67, "measurement_basis": "author-reported thermal melting midpoint"},
        notes="pH 10 applies during the melting measurement. Temperature is the observed transition midpoint.",
    )

    yield _row(
        *source, "Fig. 6b, SP1 pH 10 trace; Results, pp. 573–574",
        *study_family, "sp1_ph10_cd_spectrum_shape", "reference_cd_spectral_shape_at_alkaline_ph", path,
        **common, label_kind="qualitative", unit="category",
        readout={"method": "circular dichroism", "measurement_temperature": "room temperature", "ph": 10},
        measurement={
            "qualitative_value": "native_like_cd_spectrum", "reported_comparator": "native monellin at pH 7",
            "measurement_basis": "author interpretation of spectral shape",
        },
        notes="The spectrum was recorded in the pH 10 solution. No absolute ellipticity was transcribed.",
    )
