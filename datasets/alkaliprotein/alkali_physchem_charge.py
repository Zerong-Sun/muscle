"""Independent-site protonation and charge descriptors for protein queries."""

import math
from collections import defaultdict

from integrity_scores import finite_number, nonempty_text

PKA_SOURCE = (
    "https://github.com/kimrutherford/EMBOSS/blob/474664aa2e37f669a216cb21a80899bb0499163f"
    "/emboss/data/Epk.dat"
)
SIDECHAIN_PKA = {"C": 8.5, "D": 3.9, "E": 4.1, "H": 6.5, "K": 10.8, "R": 12.5, "Y": 10.1}
ACIDIC_SIDECHAINS = frozenset("CDEY")
MODEL_RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWYX")
TERMINAL_GROUPS = {
    "n": ("free amine", 7.5, 1),
    "c": ("free carboxyl", 3.6, -1),
}
TERMINAL_ALIASES = {
    "free carboxylate": "free carboxyl",
    "n-acetyl": "acetyl",
    "n-acetylated": "acetyl",
    "c-amidated": "amide",
    "amidated": "amide",
}
NEUTRAL_TERMINI = {"n": "acetyl", "c": "amide"}


def protonated_fraction(ph, pka):
    difference = ph - pka
    power = 10.0 ** -abs(difference)
    return (power if difference >= 0 else 1.0) / (1.0 + power)


def group_charge(ph, pka, sign):
    if ph is None:
        return None
    if pka is None:
        return 0.0
    return -protonated_fraction(pka, ph) if sign < 0 else protonated_fraction(ph, pka)


def validate_sequence(sequence):
    if not isinstance(sequence, str) or not sequence or set(sequence) - MODEL_RESIDUES:
        raise ValueError("Expected a nonempty uppercase protein sequence (X allowed)")


def charge_by_position(sequence: str, ph: float, *, pka: dict[str, float] | None = None):
    """Return side-chain charge in elementary-charge units, with None for X."""
    validate_sequence(sequence)
    ph = finite_number(ph, "pH")
    overrides = {} if pka is None else pka
    if not isinstance(overrides, dict) or overrides.keys() - SIDECHAIN_PKA.keys():
        raise ValueError("Side-chain pKa overrides must name a titratable residue")
    parameters = {
        **SIDECHAIN_PKA,
        **{k: finite_number(v, f"pKa.{k}") for k, v in overrides.items()},
    }
    return [
        None
        if residue == "X"
        else group_charge(ph, parameters.get(residue), -1 if residue in ACIDIC_SIDECHAINS else 1)
        for residue in sequence
    ]


def read_pka_overrides(options, chains):
    entries = options.get("pka_overrides", [])
    if not isinstance(entries, list):
        raise ValueError("pka_overrides must be a list of records")
    by_chain = defaultdict(dict)
    for entry in entries:
        if not isinstance(entry, dict) or "pka" not in entry:
            raise ValueError("Each pKa override requires a pka value or explicit null")
        chain = nonempty_text(entry.get("chain_id"), "pKa override chain_id")
        position = entry.get("position")
        sequence = chains.get(chain, "")
        if type(position) is not int or not 1 <= position <= len(sequence):
            raise ValueError("pKa override needs an existing chain and 1-based position")
        residue = sequence[position - 1]
        if residue != entry.get("residue") or residue not in SIDECHAIN_PKA:
            raise ValueError("pKa override must match a titratable residue in the stated sequence")
        if position in by_chain[chain]:
            raise ValueError("Repeated pKa override for the same chain and position")
        pka = entry["pka"]
        source = nonempty_text(entry.get("source"), "pKa override source")
        by_chain[chain][position] = (None if pka is None else finite_number(pka, "pKa"), source)
    return by_chain


def sum_when_known(values):
    values = list(values)
    return None if None in values else math.fsum(values)


def charge_values(ph, reference_ph, pka, sign):
    charge = group_charge(ph, pka, sign)
    reference = group_charge(reference_ph, pka, sign)
    return {
        "charge_e": charge,
        "reference_charge_e": reference,
        "delta_charge_e": charge - reference if charge is not None else None,
        "protonated_fraction": protonated_fraction(ph, pka)
        if ph is not None and pka is not None
        else None,
        "reference_protonated_fraction": protonated_fraction(reference_ph, pka)
        if pka is not None
        else None,
    }


def terminal_charges(declared, ph, reference_ph):
    rows = {}
    for end, (free, pka, sign) in TERMINAL_GROUPS.items():
        form = declared.get(end)
        if form is not None:
            form = " ".join(nonempty_text(form, "terminal chemistry").casefold().split())
            form = TERMINAL_ALIASES.get(form, form)
        if form is not None and form not in {free, NEUTRAL_TERMINI[end]}:
            rows[end] = {
                "form": form,
                "status": "unsupported_terminal_chemistry",
                **dict.fromkeys(charge_values(ph, reference_ph, None, sign)),
                "pka": None,
            }
            continue
        active_pka = pka if form in (None, free) else None
        rows[end] = {
            "form": form or free,
            "status": "assumed_free" if form is None else "declared",
            "pka": active_pka,
            **charge_values(ph, reference_ph, active_pka, sign),
        }
    return rows


def isoelectric_point(groups):
    """Estimate a unique neutral point within pH 0 through 14."""
    multiplicity = defaultdict(int)
    for pka, sign in groups:
        if pka is not None:
            multiplicity[pka, sign] += 1

    def total(ph):
        return math.fsum(count * group_charge(ph, *group) for group, count in multiplicity.items())

    low, high = 0.0, 14.0
    if {sign for _, sign in multiplicity} != {-1, 1}:
        return None
    low_charge, high_charge = total(low), total(high)
    if low_charge == 0 and high_charge < 0:
        return low
    if low_charge > 0 and high_charge == 0:
        return high
    if not low_charge > 0 > high_charge:
        return None
    for _ in range(42):
        midpoint = (low + high) / 2
        if total(midpoint) > 0:
            low = midpoint
        else:
            high = midpoint
    return (low + high) / 2


def chain_charge_report(sequence, ph, reference_ph, termini, overrides, copies):
    unknown = [position for position, residue in enumerate(sequence, 1) if residue == "X"]
    sites = []
    groups = []
    for position, residue in enumerate(sequence, 1):
        if residue not in SIDECHAIN_PKA:
            continue
        pka, source = overrides.get(position, (SIDECHAIN_PKA[residue], PKA_SOURCE))
        sign = -1 if residue in ACIDIC_SIDECHAINS else 1
        groups.append((pka, sign))
        sites.append(
            {
                "position": position,
                "residue": residue,
                "pka": pka,
                "pka_source": source,
                "status": "non_titratable" if pka is None else "titratable",
                **charge_values(ph, reference_ph, pka, sign),
            }
        )
    ends = terminal_charges(termini, ph, reference_ph)
    groups.extend((ends[end]["pka"], sign) for end, (_, _, sign) in TERMINAL_GROUPS.items())
    unsupported_termini = [
        end for end, row in ends.items() if row["status"] == "unsupported_terminal_chemistry"
    ]
    complete = not unknown and not unsupported_termini
    values = sites + list(ends.values())
    charge = sum_when_known(row["charge_e"] for row in values) if complete else None
    reference = sum_when_known(row["reference_charge_e"] for row in values) if complete else None
    acidic_sites = [row for row in sites if row["residue"] in "DE"]
    return {
        "status": "partial_charge"
        if not complete
        else "ph_unavailable"
        if ph is None
        else "calculated",
        "length": len(sequence),
        "copy": copies,
        "net_charge_e": charge,
        "reference_charge_e": reference,
        "delta_charge_e": charge - reference if charge is not None else None,
        "net_charge_per_100_residues_e": 100.0 * charge / len(sequence)
        if charge is not None
        else None,
        "estimated_isoelectric_point_ph": isoelectric_point(groups) if complete else None,
        "known_de_sidechain_charge_e": sum_when_known(row["charge_e"] for row in acidic_sites)
        if ph is not None
        else None,
        "unknown_residue_positions": unknown,
        "termini": ends,
        "sites": sites,
    }


def complex_charge_report(chains):
    if not chains or any(row["copy"] is None for row in chains.values()):
        return {"status": "chain_stoichiometry_unavailable", "net_charge_e": None}
    complete = all(row["status"] != "partial_charge" for row in chains.values())
    totals = {}
    for field in ("net_charge_e", "reference_charge_e", "delta_charge_e"):
        if any(row[field] is None for row in chains.values()):
            totals[field] = None
            continue
        try:
            terms = [row[field] * row["copy"] for row in chains.values()]
            if not all(math.isfinite(value) for value in terms):
                raise OverflowError
            totals[field] = math.fsum(terms)
        except OverflowError as exc:
            raise ValueError("Copy numbers yield an unrepresentable complex charge") from exc
    status = "partial_charge"
    if complete:
        status = "calculated" if totals["net_charge_e"] is not None else "ph_unavailable"
    return {"status": status, **totals}


def build_charge_report(chains, copies, termini, options, ph):
    """Compute charge descriptors using explicitly supplied chain ends and stoichiometry."""
    if not isinstance(options, dict):
        raise ValueError("physchem.charge requires an object")
    unknown = options.keys() - {"reference_ph", "pka_overrides"}
    if unknown:
        raise ValueError(f"Unknown physchem.charge options: {', '.join(sorted(unknown))}")
    if ph is not None:
        ph = finite_number(ph, "pH")
    reference_ph = finite_number(options.get("reference_ph", 7.0), "reference_ph")
    for sequence in chains.values():
        validate_sequence(sequence)
    if copies.keys() - chains.keys() or any(type(n) is not int or n <= 0 for n in copies.values()):
        raise ValueError("Copy numbers must be positive integers for known chains")
    if termini.keys() - chains.keys():
        raise ValueError("Terminal chemistry must name a known chain")
    overrides = read_pka_overrides(options, chains)
    rows = {
        chain: chain_charge_report(
            sequence, ph, reference_ph, termini.get(chain, {}), overrides[chain], copies.get(chain)
        )
        for chain, sequence in chains.items()
    }
    status = "sequence_unavailable"
    if rows:
        status = "calculated" if ph is not None else "ph_unavailable"
        if any(row["status"] == "partial_charge" for row in rows.values()):
            status = "partial_charge"
    return {
        "status": status,
        "ph": ph,
        "reference_ph": reference_ph,
        "model": {
            "id": "henderson_hasselbalch_emboss_6_6_v1",
            "source": PKA_SOURCE,
            "unit": "elementary_charge_e",
            "sidechain_pka": dict(SIDECHAIN_PKA),
            "terminal_pka": {end: data[1] for end, data in TERMINAL_GROUPS.items()},
            "assumptions": [
                "Independent ionization at fixed pKa, with no buffer or temperature correction.",
                "Unmodified side chains and free thiols unless explicitly overridden.",
                "Unspecified termini are estimated as free amine and carboxyl.",
            ],
        },
        "chains": rows,
        "complex": complex_charge_report(rows),
    }
