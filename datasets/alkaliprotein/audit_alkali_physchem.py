"""Reproduce the no-training calculation examples and source-based checks."""

import argparse
import csv
import io
import json
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen
from zipfile import ZipFile

from alkali_physchem import resolve_structure_paths
from alkali_risk_score import build_risk_report, write_table
from ph_tolerance_profile import physchem_profile_batch, write_physchem_points

ANCHORS = Path(__file__).with_name("validation") / "physchem_anchors.json"
PILHAL = "https://doi.org/10.1038/s42004-024-01374-1"
PILHAL_TRACE = "Copasi_input/Ac_NGAA_pH78_328K/AsnToAsp_T328K_pH7.8.dat"
PILHAL_DATA_SHA = "cbbe4fad1d264f6cf0a45f22bf8db26d1350d9edb4669ff832f9b91dcf6b3d06"
ASSEMBLY = "https://www.rcsb.org/structure/1YPI"
ASSEMBLY_SHA = "51a40b48a4eb63cea42c76e7e632af4677d68f9d5b7139b547cc05d827dc46e3"
NIST_FASTA = "https://data.nist.gov/od/ds/mds2-2396/NISTmAb.fasta"
NIST_FASTA_SHA = "061955c08793aa8f4933255aaa578fcf89a3835a5c5b0e31eff6a8f4309940c4"
PUBLIC_INPUTS = {
    "1YPI-assembly1.cif": ("https://files.rcsb.org/download/1YPI-assembly1.cif", ASSEMBLY_SHA),
    "pilhal2024-supplementary-data4.zip": (
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs42004-024-01374-1/"
        "MediaObjects/42004_2024_1374_MOESM7_ESM.zip",
        PILHAL_DATA_SHA,
    ),
    "nist_rm8671.fasta": (NIST_FASTA, NIST_FASTA_SHA),
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def json_output(path, data):
    path.write_text(
        json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


def public_input(path, name, download):
    url, expected = PUBLIC_INPUTS[name]
    if not path.is_file():
        if not download:
            raise ValueError(
                f"Missing {path}; use --download-public-inputs or supply the source file"
            )
        with urlopen(url, timeout=30) as response:
            contents = response.read(8 * 1024 * 1024 + 1)
        if sha256(contents).hexdigest() != expected:
            raise ValueError(f"Unexpected content at the public source for {name}")
        with NamedTemporaryFile(dir=path.parent, delete=False) as temporary:
            staged = Path(temporary.name)
            try:
                temporary.write(contents)
                temporary.close()
                staged.replace(path)
            finally:
                staged.unlink(missing_ok=True)
    if digest(path) != expected:
        raise ValueError(f"Public input checksum mismatch: {path}")
    return path


def peptide_charge_check(anchor):
    rows = []
    for residues, observed in anchor["pI_by_residue_count"].items():
        length = int(residues)
        predicted = build_risk_report(
            {
                "case_id": f"Asp{length}",
                "sequence": "D" * length,
                "conditions": anchor["conditions"],
                "physchem": {},
            }
        )["physchem"]["charge"]["chains"]["A"]["estimated_isoelectric_point_ph"]
        rows.append(
            {
                "residues": length,
                "measured_pI": observed,
                "fixed_pka_pI": predicted,
                "signed_pI_error": predicted - observed,
            }
        )
    return {
        "source": anchor["source"],
        "locator": anchor["locator"],
        "conditions": anchor["conditions"],
        "mean_absolute_pI_error": sum(abs(row["signed_pI_error"]) for row in rows) / len(rows),
        "rows": rows,
    }


def site_checks(fasta, anchors):
    nist = anchors["nistmab_deamidation"]
    data = fasta.read_text(encoding="utf-8")
    heavy, light = ["".join(record.splitlines()[1:]) for record in data.split(">")[1:]]
    sequences = {"H": heavy, "L": light}
    annotations = build_risk_report(
        {
            "case_id": "NIST-RM8671",
            "chains": [{"chain_id": chain, "sequence": seq} for chain, seq in sequences.items()],
            "conditions": nist["conditions"],
            "physchem": {},
        }
    )["physchem"]["chemical_sites"]
    prioritized = {
        (row["chain_id"], row["start"])
        for row in annotations
        if row["mechanism"] == "asn_deamidation" and row["review_priority"] == -2
    }
    classified = {label: set() for label in ("T", "F")}
    for site in nist["sites"]:
        chain, position = site["chain"], site["position"]
        if not 1 <= position <= len(sequences[chain]) or (
            sequences[chain][position - 1 : position + 1] != site["dipeptide"]
        ):
            raise ValueError(f"Published NISTmAb context differs at {chain}:{position}")
        classified[site["source_class"]].add((chain, position))
    vansv = anchors["vansv_cleavage"]
    cleavage = build_risk_report(
        {
            "case_id": "VANSV",
            "sequence": vansv["sequence"],
            "conditions": vansv["conditions"],
            "physchem": {},
        }
    )
    (candidate,) = cleavage["physchem"]["backbone_candidates"]
    if any(candidate[key] != value for key, value in vansv["reported_site"].items()) or (
        candidate["negative_score"] is not None
    ):
        raise ValueError("VANSV must reproduce the reported candidate bond without a score")
    return {
        "deamidation": {
            "source": nist["source"],
            "locator": nist["locator"],
            "reference_sequence_sha256": digest(fasta),
            "scope": "One reference antibody; author F includes low or unquantifiable change.",
            "author_hotspots": sorted(classified["T"]),
            "flagged_hotspots": sorted(prioritized & classified["T"]),
            "author_F_labels": len(classified["F"]),
            "flagged_F_labels": sorted(prioritized & classified["F"]),
        },
        "cleavage": {
            "source": vansv["source"],
            "locator": vansv["locator"],
            "scope": "Published VANSV complementary fragments and matching sequence prompt.",
            "candidate": candidate,
        },
    }


def pilhal_example(data):
    if digest(data) != PILHAL_DATA_SHA:
        raise ValueError("Expected the unchanged publisher Supplementary Data 4 ZIP")
    with ZipFile(data) as archive:
        trace = list(
            csv.DictReader(io.StringIO(archive.read(PILHAL_TRACE).decode()), delimiter="\t")
        )
    first, last = float(trace[0]["time"]), float(trace[-1]["time"])
    at_two = next(row for row in trace if float(row["time"]) == 2)
    exposure = {
        "ph": 7.8,
        "temperature_c": 55,
        "buffer": "sodium phosphate",
        "buffer_molar": 0.05,
        "formulation": "500 uL peptide buffer + 45 uL D2O + 5 uL DSS and sodium azide solution",
    }
    identity = {
        "construct_id": "pilhal2024-ac-ngaa-amide",
        "molecular_form": "synthetic N-acetyl, C-amidated NGAA tetrapeptide",
    }
    readout = {"measurement_state": "during_exposure", "recovery_protocol": {}}
    sequence = "NGAA"
    ends = {"n": "acetyl", "c": "amide"}
    case = {
        "case_id": "pilhal-ngaa",
        **identity,
        **readout,
        "chains": [{"chain_id": "A", "sequence": sequence, "copy": 1, "termini": ends}],
        "ph_values": [7.8, 8, 9, 10],
        "conditions": {**{k: v for k, v in exposure.items() if k != "ph"}, "duration_h": 2},
        "physchem": {
            "kinetics": [
                {
                    "rate_id": "pilhal2024-table1-ph7.8-55c-asn1",
                    "model": "irreversible_first_order",
                    "reference": "same_construct_fitted_initial_parent_signal",
                    "endpoint": "chemical_site",
                    "reaction": "asn1_parent_signal_loss",
                    "site": {"chain_id": "A", "start": 1, "end": 1, "sequence": "N"},
                    "construct": {
                        **identity,
                        "chains": {
                            "A": {
                                "sequence_sha256": sha256(sequence.encode()).hexdigest(),
                                "copy": 1,
                                "termini": ends,
                            }
                        },
                    },
                    "exposure": exposure,
                    **readout,
                    "time_range_h": [first, last],
                    "rate_per_h": 0.267,
                    "source": {
                        "url": PILHAL,
                        "locator": "Table 1 k1; Eq. (3); Supplementary Data 4, pH 7.8/328 K trace",
                        "quantity": "normalized_unmodified_site_signal_proxy",
                        "fit_error_as_reported_per_h": 0.004,
                        "scope": "Parent Asn NMR signal model with a fitted initial amplitude.",
                    },
                }
            ]
        },
    }
    signal = float(at_two["Asn"])
    comparison = {
        "source": PILHAL,
        "source_zip_sha256": PILHAL_DATA_SHA,
        "source_member": PILHAL_TRACE,
        "observed_time_range_h": [first, last],
        "original_sample_count": len(trace),
        "first_measured_time_h": first,
        "parent_signal_a_u_at_2h": signal,
        "parent_over_four_signals_fraction_at_2h": signal
        / sum(
            float(at_two[key])
            for key in (
                "Asn",
                "Alpha-Asp",
                "Beta-Asp",
                "Suc",
            )
        ),
        "parent_over_first_measured_signal_fraction_at_2h": signal / float(trace[0]["Asn"]),
        "scope": "Alternative signal ratios, neither with a directly observed untreated T0.",
    }
    return case, comparison


def assembly_example(path):
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    if digest(path) != ASSEMBLY_SHA:
        raise ValueError("Expected the unchanged RCSB 1YPI assembly 1 mmCIF")
    structure = MMCIF2Dict(str(path))
    (sequence,) = structure["_entity_poly.pdbx_seq_one_letter_code_can"]
    sequence = "".join(sequence.split())
    if len(sequence) != 247:
        raise ValueError("1YPI must retain the deposited 247-residue polymer sequence")
    return {
        "case_id": "yeast-tim-interface",
        "construct_id": "pdb-1ypi-assembly-1",
        "chains": [{"chain_id": "TIM", "copy": 2, "sequence": sequence}],
        "ph_values": [7, 8, 9, 10, 11, 12],
        "physchem": {
            "structure": {
                "path": path.name,
                "source": ASSEMBLY,
                "chain_map": {"A": "TIM", "B": "TIM"},
                "biological_assembly": {"id": "1", "source": ASSEMBLY},
            }
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "output", type=Path, help="Directory for verified public inputs and generated reports"
    )
    parser.add_argument(
        "--archive", type=Path, help="Optional legacy source-review directory for NISTmAb FASTA"
    )
    parser.add_argument(
        "--download-public-inputs", action="store_true", help="Fetch missing pinned public inputs"
    )
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    inputs = {
        name: public_input(
            args.archive / "niu2024-nistmab" / name
            if args.archive is not None and name == "nist_rm8671.fasta"
            else output / name,
            name,
            args.download_public_inputs,
        )
        for name in PUBLIC_INPUTS
    }
    anchors = json.loads(ANCHORS.read_bytes())
    rate_case, rate_comparison = pilhal_example(inputs["pilhal2024-supplementary-data4.zip"])
    cases = [
        {
            "case_id": "D24-charge",
            "sequence": "D" * 24,
            "ph_values": [7, 8, 9, 10, 11, 12],
            "conditions": {"temperature_c": 25, "duration_h": 1},
            "physchem": {},
        },
        assembly_example(inputs["1YPI-assembly1.cif"]),
        rate_case,
    ]
    resolved, _ = resolve_structure_paths(cases, output)
    profiles, reports = physchem_profile_batch(resolved)
    d24, tim, rate = [profile["points"] for profile in profiles["profiles"]]
    d24_ph10 = next(point["physchem"] for point in d24 if point["ph"] == 10)
    (matched,) = rate[0]["physchem"]["kinetics"]["matched"]
    if matched["negative_score"] is not None or matched["retained_fraction"] is not None:
        raise ValueError("The source signal must not be exported as retention or a signed score")
    if any(point["physchem"]["kinetics"]["matched"] for point in rate[1:]):
        raise ValueError("The source signal must be withheld away from the experimental pH")
    rate_comparison["fitted_parent_signal_fraction_at_2h"] = matched["signal_fraction"]
    interface = [point["physchem"]["structure"]["physical_assembly"] for point in tim]
    if any(
        item["status"] != "calculated" or item["retained_fraction"] is not None
        for item in interface
    ):
        raise ValueError("1YPI validation requires geometry with no inferred assembly retention")
    if len({item["buried_sasa_a2"] for item in interface}) != 1:
        raise ValueError(
            "Fixed coordinates must retain the same interface area throughout the grid"
        )
    json_output(output / "cases.json", cases)
    json_output(output / "profiles.json", profiles)
    write_physchem_points(profiles["profiles"], output / "points.tsv")
    write_table(reports, output / "risk.tsv")
    json_output(
        output / "validation.json",
        {
            "scope": "No fitting. Source-based verification of calculations and applicability.",
            "source_anchors_sha256": digest(ANCHORS),
            "fixed_pka_benchmark": peptide_charge_check(anchors["asp_titration"]),
            "site_replays": site_checks(inputs["nist_rm8671.fasta"], anchors),
            "D24_at_ph10": {
                "net_charge_e": d24_ph10["charge"]["chains"]["A"]["net_charge_e"],
                "annotated_charge_windows": d24_ph10["local_charge_windows"],
                "whole_chain_retained_fraction": d24_ph10["whole_chain"]["retained_fraction"],
            },
            "native_assembly": {
                "source": ASSEMBLY,
                "coordinates_sha256": ASSEMBLY_SHA,
                "buried_sasa_a2": interface[0]["buried_sasa_a2"],
                "interface_charge_contacts": len(interface[0]["inter_chain_charge_contacts"]),
                "alkaline_assembly_retention": None,
            },
            "NMR_rate_replay": rate_comparison,
        },
    )


if __name__ == "__main__":
    main()
