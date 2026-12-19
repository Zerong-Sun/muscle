"""Assemble interpretable physicochemical calculations in the AlkaliProtein query path."""

import math

from integrity_scores import finite_number, nonempty_text

PHYSICOCHEMICAL_SCOPE = (
    "Calculated charge and native geometry are descriptors. Sequence contexts are review "
    "priorities. Kinetic results retain the validated event, construct and exposure scope."
)
DEAMIDATION_STRUCTURE_SOURCE = "https://doi.org/10.1073/pnas.051002498"
ASP_ISOMERIZATION_SOURCE = "https://doi.org/10.1023/A:1018981231468"


def physicochemical_options(case):
    options = case.get("physchem")
    if not isinstance(options, dict):
        raise ValueError("physchem must be an object")
    unknown = options.keys() - {
        "charge",
        "deamidation_observations",
        "ionic_species",
        "kinetics",
        "structure",
    }
    if unknown:
        raise ValueError(f"Unknown physchem fields: {', '.join(sorted(unknown))}")
    for key in ("charge", "structure"):
        if key in options and not isinstance(options[key], dict):
            raise ValueError(f"physchem.{key} must be an object")
    if "kinetics" in options and not isinstance(options["kinetics"], list):
        raise ValueError("physchem.kinetics must be a list of sourced rate records")
    if "deamidation_observations" in options and not isinstance(
        options["deamidation_observations"], list
    ):
        raise ValueError("physchem.deamidation_observations must be a list of site objects")
    return options


def deamidation_observation_lookup(entries, chains):
    """Index declared S1–S12 observations by Asn coordinate."""
    lookup = {}
    for entry in entries:
        if not isinstance(entry, dict):
            raise ValueError("Each deamidation observation must be an object")
        chain, position = entry.get("chain_id"), entry.get("position")
        sequence = chains.get(chain) if isinstance(chain, str) else None
        if (
            sequence is None
            or type(position) is not int
            or not 1 <= position <= len(sequence)
            or sequence[position - 1] != "N"
        ):
            raise ValueError("Deamidation observations must name an Asn by chain and position")
        if (chain, position) in lookup:
            raise ValueError(f"Repeated deamidation observations for {chain}:{position}")
        source = nonempty_text(entry.get("source"), "deamidation_observations.source")
        observations = entry.get("observations")
        glycosylated = entry.get("glycosylated", False)
        if type(glycosylated) is not bool:
            raise ValueError("deamidation_observations.glycosylated must be true or false")
        lookup[(chain, position)] = {
            "observations": observations,
            "glycosylated": glycosylated,
            "source": source,
        }
    return lookup


def asn_deamidation_coefficient(sequence, offset, declared):
    from alkali_deamidation_coefficient import deamidation_coefficient

    if offset == 0 or offset == len(sequence) - 1:
        return {
            "pentapeptide": None,
            "half_life_days": None,
            "half_life_basis": "chain_terminal_asn",
            "deamidation_coefficient_days": None,
            "status": "chain_terminal_asn",
        }
    result = deamidation_coefficient(
        sequence[offset - 1],
        "N",
        sequence[offset + 1],
        declared["observations"] if declared else None,
        glycosylated=bool(declared and declared["glycosylated"]),
    )
    if declared:
        result["structure_observation_source"] = declared["source"]
    return result


def resolve_structure_paths(cases, base):
    """Resolve relative coordinate files against the cases JSON directory."""
    resolved = []
    paths = set()
    for case in cases:
        if not isinstance(case, dict):
            raise ValueError("Each case must be an object")
        if "physchem" in case and (structure := physicochemical_options(case).get("structure")):
            filename = nonempty_text(structure.get("path"), "physchem.structure.path")
            path = (base / filename).resolve()
            paths.add(path)
            case = {
                **case,
                "physchem": {
                    **case["physchem"],
                    "structure": {
                        **structure,
                        "path": str(path),
                    },
                },
            }
        resolved.append(case)
    return resolved, paths


def ionic_strength_report(conditions, options):
    declared = conditions.get("ionic_strength_molar")
    if declared is not None:
        declared = finite_number(declared, "ionic_strength_molar")
        if declared < 0:
            raise ValueError("ionic_strength_molar must be nonnegative")
    ions = options.get("ionic_species")
    if ions is None:
        return {
            "molar": declared,
            "status": "declared" if declared is not None else "not_specified",
        }
    if not isinstance(ions, list) or not ions or not all(isinstance(row, dict) for row in ions):
        raise ValueError("physchem.ionic_species must list the final ionic species")
    amounts = []
    seen = set()
    for row in ions:
        name = nonempty_text(row.get("ion"), "ionic_species.ion")
        molar = finite_number(row.get("molar"), "ionic_species.molar")
        valence = row.get("charge")
        if molar < 0 or type(valence) is not int or valence == 0:
            raise ValueError("An ionic species requires nonnegative molar and nonzero valence")
        if name.casefold() in seen:
            raise ValueError(f"Repeated ionic species: {name}")
        seen.add(name.casefold())
        amounts.append((molar, float(finite_number(valence, "ionic_species.charge"))))
    try:
        ionic_strength = math.fsum(molar * (charge / 2) * charge for molar, charge in amounts)
        imbalance = math.fsum(molar * charge for molar, charge in amounts)
    except (OverflowError, ValueError) as exc:
        raise ValueError("Ionic species exceed the supported numeric range") from exc
    if not math.isfinite(ionic_strength) or not math.isfinite(imbalance):
        raise ValueError("Ionic species exceed the supported numeric range")
    balanced = abs(imbalance) <= max(1e-8, ionic_strength * 1e-6)
    if (
        declared is not None
        and balanced
        and not math.isclose(declared, ionic_strength, rel_tol=1e-6, abs_tol=1e-8)
    ):
        raise ValueError("Declared ionic strength differs from the supplied final ionic species")
    return {
        "molar": ionic_strength if balanced else declared,
        "status": "calculated_from_declared_species" if balanced else "unbalanced_species_input",
        "listed_species_ionic_strength_molar": ionic_strength,
        "listed_species_charge_balance_molar": imbalance,
    }


def module_exposure(conditions):
    """Translate query conditions into module exposure, or None when out of range."""
    from mechanisms.common import normalize_exposure

    try:
        return normalize_exposure(
            {
                key: conditions.get(key)
                for key in ("ph", "temperature_c", "alkali")
                if conditions.get(key) is not None
            }
        )
    except ValueError:
        return None


def cleavage_review_sites(chains, exposure):
    """Asn-Ser bonds that module M2 scores inside its published pH span."""
    if exposure is None:
        return []
    from mechanisms.common import WITHIN
    from mechanisms.m2_cleavage import rule_sites

    return [
        {**entry, "chain_id": chain}
        for chain, sequence in chains.items()
        for entry in rule_sites(sequence, exposure=exposure, rule_ids={"asn_ser"})
        if entry["regime"] == WITHIN
    ]


def mechanism_sites(chains, ph, review_windows, surface, deamidation=None, exposure=None):
    deamidation = deamidation or {}
    chemical, backbone = [], []
    for chain, sequence in chains.items():
        for offset, residue in enumerate(sequence):
            if residue not in "NQDC":
                continue
            start = offset + 1
            motif = sequence[offset : offset + 2]
            is_alkaline = ph is not None and ph >= 7
            common = {
                "chain_id": chain,
                "start": start,
                "end": start,
                "sequence": residue,
                "context_sequence": sequence[max(0, offset - 4) : offset + 5],
                "motif": motif,
                "native_sasa_a2": surface.get((chain, start)),
                "negative_score": None,
            }
            if residue == "N":
                prioritized = motif == "NG" and is_alkaline
                chemical.append(
                    {
                        **common,
                        "mechanism": "asn_deamidation",
                        "mechanism_module": "M1",
                        "review_priority": -2 if prioritized else None,
                        "status": "sequence_review_only"
                        if prioritized
                        else "sequence_context_only",
                        "source": DEAMIDATION_STRUCTURE_SOURCE,
                        "deamidation_coefficient": asn_deamidation_coefficient(
                            sequence, offset, deamidation.get((chain, start))
                        ),
                    }
                )
            elif residue == "Q":
                chemical.append(
                    {
                        **common,
                        "mechanism": "gln_deamidation",
                        "mechanism_module": "M1",
                        "review_priority": None,
                        "status": "sequence_context_only",
                    }
                )
            elif motif == "DG":
                chemical.append(
                    {
                        **common,
                        "mechanism": "asp_isoasp_isomerization_context",
                        "mechanism_module": "M1",
                        "review_priority": None,
                        "status": "sequence_context_only",
                        "source": ASP_ISOMERIZATION_SOURCE,
                    }
                )
            elif residue == "C":
                chemical.append(
                    {
                        **common,
                        "mechanism": "cysteine_redox_context",
                        "mechanism_module": "M3",
                        "review_priority": None,
                        "status": "free_thiol_and_disulfide_status_unverified",
                    }
                )
    for entry in cleavage_review_sites(chains, exposure):
        chain, start = entry["chain_id"], entry["start"]
        sequence = chains[chain]
        backbone.append(
            {
                "chain_id": chain,
                "start": start,
                "end": entry["end"],
                "sequence": entry["residues"],
                "context_sequence": sequence[max(0, start - 5) : start + 4],
                "motif": entry["residues"],
                "native_sasa_a2": surface.get((chain, start)),
                "negative_score": None,
                "mechanism": entry["mechanism"],
                "mechanism_module": "M2",
                "review_priority": -1,
                "status": "sequence_review_only",
                "source": entry["external_sources"][0],
            }
        )
    for row in review_windows:
        if row["mechanism_or_axis"] == "asn_pro_ammonia_cleavage_context":
            peptide = chains[row["chain_id"]][row["start"] - 1 : row["end"]]
            backbone.append(
                {
                    "chain_id": row["chain_id"],
                    "start": row["start"],
                    "end": row["end"],
                    "sequence": peptide,
                    "motif": peptide,
                    "context_sequence": row["context_sequence"],
                    "mechanism": row["mechanism_or_axis"],
                    "mechanism_module": "M2",
                    "review_priority": row["review_priority"],
                    "status": "sequence_review_only",
                    "negative_score": None,
                    "source": row["sources"][0],
                }
            )
    chemical.sort(
        key=lambda row: (
            row["review_priority"] is None,
            row["mechanism"],
            row["native_sasa_a2"] is None,
            -(row["native_sasa_a2"] or 0),
            row["chain_id"],
            row["start"],
        )
    )
    backbone.sort(key=lambda row: (row["chain_id"], row["start"], row["end"]))
    return chemical, backbone


def mechanism_module_reports(chains, exposure):
    """Run the four mechanism modules on each canonical chain from its sequence alone."""
    from mechanisms import score_construct, summarize
    from mechanisms.common import CANONICAL

    reports = {}
    for chain, sequence in chains.items():
        if exposure is None:
            reports[chain] = {"status": "exposure_outside_module_range"}
        elif set(sequence) - CANONICAL:
            reports[chain] = {"status": "non_canonical_sequence"}
        else:
            reports[chain] = summarize(score_construct(sequence, exposure=exposure))
    return reports


def build_physchem_report(case, chains, copies, termini, review_windows):
    from alkali_physchem_charge import build_charge_report
    from alkali_physchem_kinetics import build_kinetics_report

    options = physicochemical_options(case)
    conditions = case.get("conditions", {})
    ph = conditions.get("ph")
    if ph is not None:
        ph = finite_number(ph, "conditions.ph")
    charge_options = options.get("charge", {})
    charge = build_charge_report(chains, copies, termini, charge_options, ph)
    structure_options = options.get("structure")
    structure = {
        "status": "structure_not_supplied",
        "physical_shape": {"status": "structure_not_supplied", "retained_fraction": None},
        "physical_assembly": {"status": "structure_not_supplied", "retained_fraction": None},
    }
    surface = {}
    if structure_options:
        from alkali_physchem_structure import build_structure_report

        reference_ph = charge_options.get("reference_ph", 7.0)
        structure = build_structure_report(
            chains, copies, structure_options, ph, reference_ph, charge_report=charge
        )
        surface = surface_lookup(structure)
    deamidation = deamidation_observation_lookup(
        options.get("deamidation_observations", []), chains
    )
    exposure = module_exposure(conditions)
    chemical, backbone = mechanism_sites(
        chains, ph, review_windows, surface, deamidation, exposure=exposure
    )
    local_charge = [
        local_charge_window(row, charge, chains[row["chain_id"]])
        for row in review_windows
        if row["mechanism_or_axis"] == "acidic_composition_window"
    ]
    kinetics = build_kinetics_report(
        chains, case, options.get("kinetics", []), copies=copies, termini=termini
    )
    return {
        "schema_version": 1,
        "scope": PHYSICOCHEMICAL_SCOPE,
        "status": "calculated" if chains else "sequence_unavailable",
        "charge": charge,
        "local_charge_windows": local_charge,
        "ionic_strength": ionic_strength_report(conditions, options),
        "structure": structure,
        "whole_chain": whole_kinetic_outcome(kinetics, "intact_construct"),
        "whole_chemical": whole_kinetic_outcome(kinetics, "unchanged_construct"),
        "chemical_sites": chemical,
        "backbone_candidates": backbone,
        "mechanisms": mechanism_module_reports(chains, exposure),
        "kinetics": kinetics,
    }


def whole_kinetic_outcome(kinetics, endpoint):
    records = [row for row in kinetics["matched"] if row["endpoint"] == endpoint]
    if len(records) == 1:
        return {
            key: records[0][key]
            for key in (
                "status",
                "rate_id",
                "retained_fraction",
                "retained_fraction_bounds",
                "negative_score",
                "negative_score_bounds",
                "source",
                "reference",
            )
        }
    return {
        "status": "ambiguous_whole_construct_rates" if records else "no_whole_construct_rate",
        "retained_fraction": None,
        "retained_fraction_bounds": None,
        "negative_score": None,
        "negative_score_bounds": None,
    }


def surface_lookup(structure):
    by_role = {}
    for chain in structure.get("physical_shape", {}).get("chains", []):
        by_role.setdefault(chain["chain_id"], []).append(chain["residues"])
    return {
        (role, row["position"]): row.get("sasa_a2")
        for role, copies in by_role.items()
        if len(copies) == 1
        for row in copies[0]
    }


def local_charge_window(row, charge, sequence):
    chain = charge["chains"][row["chain_id"]]
    first, last = row["start"], row["end"]
    sites = [site for site in chain["sites"] if first <= site["position"] <= last]
    unknown = any(first <= position <= last for position in chain["unknown_residue_positions"])
    reference = None if unknown else math.fsum(site["reference_charge_e"] for site in sites)
    value = (
        None if charge["ph"] is None or unknown else math.fsum(site["charge_e"] for site in sites)
    )
    return {
        **{key: row[key] for key in ("chain_id", "start", "end", "review_priority")},
        "sequence": sequence[first - 1 : last],
        "status": "partial_charge"
        if unknown
        else "ph_unavailable"
        if value is None
        else "calculated",
        "sidechain_charge_e": value,
        "reference_sidechain_charge_e": reference,
        "delta_sidechain_charge_e": value - reference if value is not None else None,
    }


def deamidation_table_rows(row):
    result = row.get("deamidation_coefficient")
    if not result or result["half_life_days"] is None:
        return
    from alkali_deamidation_coefficient import load_model

    model = load_model()
    site = {key: row[key] for key in ("chain_id", "start", "end", "context_sequence")}
    yield {
        "section": "physchem_deamidation",
        "mechanism_or_axis": "pentapeptide_half_life",
        **site,
        "native_value": result["half_life_days"],
        "native_unit": "days at pH 7.4, 37 °C, 0.15 M Tris-HCl",
        "status": result["half_life_basis"],
        "observation_text": result["pentapeptide"],
        "source": model["half_life_source"]["url"],
        "source_locator": model["half_life_source"]["locator"],
    }
    if result["deamidation_coefficient_days"] is not None:
        yield {
            "section": "physchem_deamidation",
            "mechanism_or_axis": "deamidation_coefficient",
            **site,
            "native_value": result["deamidation_coefficient_days"],
            "native_unit": "days, smaller is more labile",
            "status": result["status"],
            "source": model["coefficient_source"]["url"],
            "source_locator": model["coefficient_source"]["locator"],
            "observation_text": result.get("structure_observation_source"),
        }


def physchem_table_rows(calculation):
    """Flatten selected calculated quantities into the existing long-format table."""
    charge = calculation["charge"]
    charge_reference = f"reference pH {charge['reference_ph']:g}"
    for chain, row in charge["chains"].items():
        for field, unit in (
            ("net_charge_e", "e"),
            ("delta_charge_e", "e"),
            ("net_charge_per_100_residues_e", "e/100 residues"),
            ("estimated_isoelectric_point_ph", "pH"),
        ):
            yield {
                "section": "physchem_charge",
                "chain_id": chain,
                "mechanism_or_axis": field,
                "native_value": row[field],
                "native_unit": unit,
                "status": row["status"],
                "reference": charge_reference,
                "source": charge["model"]["source"],
            }
    for row in calculation["local_charge_windows"]:
        yield {
            "section": "physchem_charge_window",
            "mechanism_or_axis": "local_sidechain_charge_e",
            **{key: row[key] for key in ("chain_id", "start", "end", "review_priority", "status")},
            "context_sequence": row["sequence"],
            "native_value": row["sidechain_charge_e"],
            "native_unit": "e",
            "reference": charge_reference,
            "source": charge["model"]["source"],
        }
    ionic = calculation["ionic_strength"]
    if ionic["status"] != "not_specified":
        yield {
            "section": "physchem_conditions",
            "mechanism_or_axis": "ionic_strength",
            "native_value": ionic["molar"],
            "native_unit": "mol/L",
            "status": ionic["status"],
        }
    structure = calculation["structure"]
    source = structure.get("coordinate_source", {}).get("source")
    shape = structure["physical_shape"]
    for chain in shape.get("chains", []):
        for field in ("observed_atom_sasa_a2", "observed_hydrophobic_sidechain_sasa_a2"):
            yield {
                "section": "physchem_shape",
                "mechanism_or_axis": field,
                "chain_id": chain["chain_id"],
                "native_value": chain[field],
                "native_unit": "angstrom^2",
                "status": chain["status"],
                "source": source,
                "observation_text": f"coordinate chain {chain['structure_chain_id']}",
            }
    assembly = structure["physical_assembly"]
    yield {
        "section": "physchem_assembly",
        "mechanism_or_axis": "buried_assembly_sasa_a2",
        "native_value": assembly.get("buried_sasa_a2"),
        "native_unit": "angstrom^2",
        "status": assembly["status"],
        "source": assembly.get("source"),
    }
    for contacts, axis in (
        (shape.get("intra_chain_charge_contacts", []), "shape"),
        (assembly.get("inter_chain_charge_contacts", []), "assembly"),
    ):
        for pair in contacts:
            first, second = pair["first"], pair["second"]
            yield {
                "section": f"physchem_{axis}_contact",
                "mechanism_or_axis": "delta_sidechain_charge_product_e2",
                "chain_id": first["chain_id"],
                "start": first["position"],
                "end": first["position"],
                "observation_text": (
                    f"{first['structure_chain_id']}:{first['position']} — "
                    f"{second['structure_chain_id']}:{second['position']}"
                ),
                "native_value": pair["delta_sidechain_charge_product_e2"],
                "native_unit": "e^2",
                "status": "calculated_contact_descriptor",
                "source": source,
                "reference": charge_reference,
            }
    for kind in ("chemical_sites", "backbone_candidates"):
        for row in calculation[kind]:
            yield {
                "section": f"physchem_{kind}",
                "mechanism_or_axis": row["mechanism"],
                **{
                    key: row[key]
                    for key in (
                        "chain_id",
                        "start",
                        "end",
                        "context_sequence",
                        "review_priority",
                        "status",
                    )
                },
                "source": row.get("source"),
                "native_value": row.get("native_sasa_a2"),
                "native_unit": "angstrom^2" if row.get("native_sasa_a2") is not None else None,
            }
            yield from deamidation_table_rows(row)
    for chain, report in calculation.get("mechanisms", {}).items():
        if "modules" not in report:
            continue
        for code, module in report["modules"].items():
            yield {
                "section": "physchem_mechanism_module",
                "mechanism_or_axis": f"mechanism.{code}",
                "chain_id": chain,
                "native_value": module["protein_score"],
                "native_unit": "alkali lability score 0-10, higher is less stable",
                "status": module["status"],
                "observation_text": module["name"],
            }
        prior = report["chemical_prior"]
        attribution = prior.get("attribution", "unspecified")
        origin = prior["module"] or ", ".join(prior.get("max_modules", []))
        label = f"{attribution} {origin}".strip()
        yield {
            "section": "physchem_mechanism_module",
            "mechanism_or_axis": "mechanism.chemical_prior",
            "chain_id": chain,
            "native_value": prior["score"],
            "native_unit": "alkali lability score 0-10, higher is less stable",
            "status": prior["status"],
            "observation_text": f"{prior['combination']} ({label})",
        }
    for row in calculation["kinetics"]["matched"]:
        signal_estimate = row.get("status") == "conditioned_parent_signal_estimate"
        bounds = (
            row.get("signal_fraction_bounds")
            if signal_estimate
            else row["retained_fraction_bounds"]
        ) or {}
        score_bounds = row["negative_score_bounds"] or {}
        yield {
            "section": "physchem_kinetics",
            "mechanism_or_axis": row["reaction"],
            "endpoint_id": row["rate_id"],
            "scope": "site" if row["site"] else "endpoint",
            **{key: value for key, value in (row["site"] or {}).items() if key != "sequence"},
            **{f"native_uncertainty_{side}": value for side, value in bounds.items()},
            **{f"negative_score_{side}": value for side, value in score_bounds.items()},
            "native_value": row.get("signal_fraction")
            if signal_estimate
            else row["retained_fraction"],
            "native_unit": "relative_parent_signal_fraction" if signal_estimate else "fraction",
            "negative_score": row["negative_score"],
            "status": row["status"],
            "reference": row["reference"],
            "source": row["source"]["url"],
            "source_locator": row["source"]["locator"],
        }
