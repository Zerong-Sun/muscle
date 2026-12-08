"""Attach observed Lu VH and VL references to the existing chemical observations."""

import re
from collections.abc import Iterable, Iterator
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

from build_chemical import EXPANSION_PATH, LU_DOI, LU_EXCLUDED, ROOT, YAN_DOI, _read

WORKBOOK = "alkali_data_expansion/provenance/chemical/Lu2019_sequences.xlsx"
WORKBOOK_SHA256 = "765ad8b85a522851b90018d7019a80fbdf72781032ec1af51bab20a30759a8b3"
SOURCE_TABLES = {
    "lu2019_high_pH_chemical_numeric.csv": (
        "825127dbd101f210264a76b9930a2da5314c860b0d716ab5862d4e04bbdddc07"
    ),
    "lu2019_explicit_censored_high_pH.csv": (
        "5ff5c3d4e9adbae41517c522c469aea7471e03320442dc40669767173b5f3116"
    ),
}
XML = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
AMINO_ACIDS = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]+")
DOMAIN_COLUMNS = "CDEFGHI"

# The reviewed measurement subset targets human therapeutic proteins. The workbook
# also includes antibodies outside this subset and serves only as reference evidence.
APPROVED_NAMES = frozenset(
    """
    alirocumab anifrolumab brentuximab canakinumab certolizumab cixutumumab
    crenezumab dacetuzumab dalotuzumab dupilumab elotuzumab epratuzumab evolocumab
    farletuzumab fulranumab gantenerumab gemtuzumab guselkumab imgatuzumab inotuzumab
    ipilimumab ixekizumab lebrikizumab lenzilumab lirilumab mepolizumab mogamulizumab
    natalizumab nimotuzumab ocrelizumab olaratumab olokizumab omalizumab otelixizumab
    pembrolizumab pinatuzumab polatuzumab ramucirumab rituximab robatumumab sarilumab
    sifalimumab simtuzumab tabalumab tigatuzumab trastuzumab tremelimumab urelumab
    vedolizumab
    """.split()
)


def worksheet_sequences(workbook: ZipFile, filename: str, strings: list[str]) -> dict:
    worksheet = ElementTree.fromstring(workbook.read(filename))
    result = {}
    for row in worksheet.findall("m:sheetData/m:row", XML):
        index = int(row.attrib["r"])
        if index == 1:
            continue
        values = {}
        for cell in row.findall("m:c", XML):
            column = cell.attrib["r"].removesuffix(str(index))
            if column not in {"A", *DOMAIN_COLUMNS}:
                continue
            value = cell.findtext("m:v", namespaces=XML)
            if value is not None:
                values[column] = strings[int(value)] if cell.attrib.get("t") == "s" else value
        name = values.get("A")
        if name not in APPROVED_NAMES:
            continue
        sequence = "".join(values[column] for column in DOMAIN_COLUMNS)
        if not AMINO_ACIDS.fullmatch(sequence) or name in result:
            raise ValueError(f"Lu workbook {filename} row {index}: ambiguous variable domain")
        result[name] = sequence, index
    if result.keys() != APPROVED_NAMES:
        raise ValueError(f"Lu workbook {filename}: expected all 49 reviewed mAb names")
    return result


def read_sources(root: Path) -> tuple[dict, dict, dict]:
    with ZipFile(root / EXPANSION_PATH) as archive:
        raw_workbook = archive.read(WORKBOOK)
        if sha256(raw_workbook).hexdigest() != WORKBOOK_SHA256:
            raise ValueError("Lu workbook checksum changed")
        observed = {}
        names = set()
        for name, checksum in SOURCE_TABLES.items():
            if sha256(archive.read(ROOT + name)).hexdigest() != checksum:
                raise ValueError(f"Lu source measurement table checksum changed: {name}")
            for row in _read(archive, name):
                mab = row["mab"]
                if mab in LU_EXCLUDED:
                    continue
                if (
                    mab not in APPROVED_NAMES
                    or row["construct_id"] != f"Lu2019_IgG1_{mab}"
                    or row["source_doi"] != LU_DOI
                    or row["record_id"] in observed
                ):
                    raise ValueError(
                        f"Lu measurement {row['record_id']}: unexpected specimen identity"
                    )
                observed[row["record_id"]] = row
                names.add(mab)
        if len(observed) != 58 or names != APPROVED_NAMES:
            raise ValueError("Lu measurement scope differs from the reviewed 58 observations")
    with ZipFile(BytesIO(raw_workbook)) as workbook:
        shared = ElementTree.fromstring(workbook.read("xl/sharedStrings.xml"))
        strings = [
            "".join(text.text or "" for text in item.findall(".//m:t", XML)) for item in shared
        ]
        vh = worksheet_sequences(workbook, "xl/worksheets/sheet2.xml", strings)
        vl = worksheet_sequences(workbook, "xl/worksheets/sheet3.xml", strings)
    return observed, vh, vl


def attach_lu_variable_references(root: Path, rows: Iterable[dict]) -> Iterator[dict]:
    """Link the author's named variable domains without replacing any observations."""
    observed, vh, vl = read_sources(root)
    for row in rows:
        if row["source_id"] != LU_DOI or row["local_id"] not in observed:
            yield row
            continue
        evidence = observed[row["local_id"]]
        sample = evidence["mab"]
        if (
            row["study_id"] != LU_DOI
            or row["construct_name"] != evidence["construct_id"]
            or row["task_id"] != f"igg_chemical_delta_{evidence['endpoint']}"
            or row["label_kind"] != evidence["target_kind"]
            or row["unit"] != evidence["unit"]
            or row["input_path"] != EXPANSION_PATH.as_posix()
            or row["redistribution"] != "unresolved"
        ):
            raise ValueError(f"Lu measurement {row['local_id']}: normalized observation mismatch")
        if row["sequence_status"] != "unknown" or row["chains"]:
            yield row
            continue
        chains = []
        for sheet, role, (sequence, index) in (
            ("VHs", "heavy_variable_domain", vh[sample]),
            ("VLs", "light_variable_domain", vl[sample]),
        ):
            chains.append(
                {
                    "sequence": sequence,
                    "chain_role": role,
                    "copy_number": 2,
                    "source_url": f"https://doi.org/{LU_DOI}",
                    "archive_member": WORKBOOK,
                    "source_workbook_sha256": WORKBOOK_SHA256,
                    "source_locator": f"{sheet}!A{index} and C{index}:I{index}",
                    "sequence_scope": "published_sample_variable_domain_only",
                    "reference_sequence_sha256": sha256(sequence.encode("ascii")).hexdigest(),
                }
            )
        yield {
            **row,
            "chains": chains,
            "sequence_status": "reference_only",
            "construct_metadata": {
                **row.get("construct_metadata", {}),
                "reported_sample_name": sample,
                "assayed_format": "re-expressed full IgG1 H2L2",
                "reference_scope": (
                    "Observed VH/VL of the named study specimen. The workbook provides no "
                    "complete processed heavy or light chain and no terminal or lot-level sequence."
                ),
            },
        }


YAN_FAB_URL = "https://www.rcsb.org/structure/4G3Y"
YAN_FAB_FILE = "https://files.rcsb.org/download/4G3Y.cif"
YAN_FAB_SHA256 = "7e5fd95b48ea68f2a1b8755a9840c11f777b3b3db4fa1e978ffeab952d7d5e33"
YAN_MAB2 = "Yan2018_mAb2"
YAN_MAB2_CASES = {
    "Yan2018_S2_row4_day0": 0,
    "Yan2018_S2_row4_day5": 120,
    "Yan2018_S2_row4_day7": 168,
    "Yan2018_S2_row4_day10": 240,
}

# 4G3Y v1.2 deposited polymer sequences, excluding the target entity.
FAB_LIGHT = (
    "DILLTQSPAILSVSPGERVSFSCRASQFVGSSIHWYQQRTNGSPRLLIKYASESMSGIPSRFSGSGSGTDFTLSI"
    "NTVESEDIADYYCQQSHSWPFTFGSGTNLEVKRTVAAPSVFIFPPSDEQLKSGTASVVCLLNNFYPREAKVQWKV"
    "DNALQSGNSQESVTEQDSKDSTYSLSSTLTLSKADYEKHKVYACEVTHQGLSSPVTKSFNRGEC"
)
FAB_HEAVY = (
    "EVKLEESGGGLVQPGGSMKLSCVASGFIFSNHWMNWVRQSPEKGLEWVAEIRSKSINSATHYAESVKGRFTISRD"
    "DSKSAVYLQMTDLRTEDTGVYYCSRNYYGSTYDYWGQGTTLTVSSASTKGPSVFPLAPSSKSTSGGTAALGCLVK"
    "DYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSCDK"
    "T"
)


def attach_yan_fab_reference(row: dict) -> dict:
    """Attach the deposited Fab for the four explicitly linked mAb2 observations."""
    if row["source_id"] != YAN_DOI or row["local_id"] not in YAN_MAB2_CASES:
        return row
    if (
        row["study_id"] != YAN_DOI
        or row["construct_name"] != YAN_MAB2
        or row["source_locator"] != "Supplementary Table S2, row 4"
        or row["task_id"] != "igg_site_absolute_deamidated_fraction"
        or row["label_kind"] != "point"
        or row["redistribution"] != "unresolved"
        or row["input_path"] != EXPANSION_PATH.as_posix()
        or row["exposure"].get("duration_h") != YAN_MAB2_CASES[row["local_id"]]
        or [site.get("reported_site") for site in row["site_measurements"]] != ["HC Asn57"]
    ):
        raise ValueError(f"Yan measurement {row['local_id']}: unexpected mAb2 specimen identity")
    if row["sequence_status"] != "unknown" or row["chains"]:
        return row
    return {
        **row,
        "sequence_status": "reference_only",
        "chains": [
            {
                "sequence": sequence,
                "chain_role": role,
                "copy_number": None,
                "source_url": YAN_FAB_URL,
                "source_file_url": YAN_FAB_FILE,
                "source_file_sha256": YAN_FAB_SHA256,
                "source_locator": f"4G3Y v1.2, {polymer}",
                "sequence_scope": "deposited_antibody_fab_polymer_reference_only",
                "reference_sequence_sha256": sha256(sequence.encode("ascii")).hexdigest(),
            }
            for sequence, role, polymer in (
                (FAB_LIGHT, "fab_light_chain", "entity 1, label A, author L"),
                (FAB_HEAVY, "fab_heavy_fragment", "entity 2, label B, author H"),
            )
        ],
        "construct_metadata": {
            **row.get("construct_metadata", {}),
            "reference_scope": (
                "Deposited mAb2 Fab only. Full assayed IgG backbone and lot unknown."
            ),
            "reference_linkage": (
                "Yan et al., Group IV (Asn with short-range interactions), names 4G3Y as the "
                "deposited mAb2 crystal structure; Supplementary Table S2 reports HC Asn57."
            ),
        },
    }
