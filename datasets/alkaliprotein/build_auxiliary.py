"""Extract a cited, separately labeled catalytic optimum pH reference subset."""

import csv
from hashlib import md5
from io import StringIO
from pathlib import Path
from typing import Iterator
from zipfile import ZipFile

from build_chemical import EXPANSION_PATH

MEMBER = "alkali_data_expansion/github_hf/github/ephod_pHopt_data.csv"
SOURCE = "https://doi.org/10.5281/zenodo.14252615"
MD5 = "d5d0887710e70f2aa5153c15178a6d08"
# The source is taxonomically mixed. Keep named food crops and production organisms.
ORGANISMS = {
    "Aspergillus oryzae",
    "Aspergillus oryzae RIB40",
    "Glycine max",
    "Hordeum vulgare",
    "Hordeum vulgare subsp. vulgare",
    "Kluyveromyces lactis",
    "Komagataella phaffii",
    "Oryza sativa",
    "Oryza sativa Indica Group",
    "Oryza sativa Japonica Group",
    "Saccharomyces cerevisiae",
}


def iter_auxiliary(root: Path) -> Iterator[dict]:
    """Read the original licensed EpHod artifact once, without the mirrors."""
    with ZipFile(root / EXPANSION_PATH) as package:
        contents = package.read(MEMBER)
    if md5(contents, usedforsecurity=False).hexdigest() != MD5:
        raise ValueError("EpHod source file does not match the Zenodo deposit")
    seen = set()
    for row in csv.DictReader(StringIO(contents.decode("utf-8-sig")), strict=True):
        organism = row["Organism"]
        if organism not in ORGANISMS:
            continue
        accession, sequence, ec_number = row["Accession"], row["Sequence"], row["EC Number"]
        optimum = float(row["pHopt"])
        key = (accession, sequence, ec_number, optimum)
        if key in seen:
            continue
        seen.add(key)
        yield {
            "source_id": "ephod_zenodo_14252615",
            "source_url": SOURCE,
            "source_locator": f"pHopt_data.csv source row {row['']}",
            "study_id": "ephod_zenodo_14252615",
            "family_id": f"enzyme_ec_{ec_number}",
            "local_id": f"ephod:{row['']}",
            "task_id": "enzyme_catalytic_ph_optimum",
            "domain": "enzyme",
            "label_kind": "point",
            "unit": "pH",
            "construct_name": accession,
            "construct_metadata": {"organism": organism, "source_accession": accession},
            "sequence_status": "reference_only",
            "chains": [{
                "sequence": sequence,
                "chain_role": "compiled_reference",
                "copy_number": None,
            }],
            "measurement": {"value": optimum},
            "exposure": {},
            "readout": {"assay": "compiled catalytic pH optimum"},
            "evidence_role": "auxiliary",
            "redistribution": "reviewed",
            "terms_url": "https://creativecommons.org/licenses/by/4.0/",
            "rights_basis": (
                "Gado et al., Machine learning prediction of enzyme optimal pH, "
                "Zenodo 14252615 (CC BY 4.0). Adapted subset with source rows retained."
            ),
            "input_path": EXPANSION_PATH.as_posix(),
        }
