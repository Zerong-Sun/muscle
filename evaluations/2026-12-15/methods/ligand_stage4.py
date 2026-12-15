"""Review matched commercial columns. No automatic product release.

Use draft(family) for a blank confirmation plan. Freeze all fields before
unblinding in an external record, including cleaning conditions in material
order, approval references, feed concentration, interim cycle, loads at both
checkpoints and whether a complete ledger is required. Currency is mandatory
when a ledger is planned or supplied. Review validates consistency only.
Authentication of approvals, timestamps and actual blinding remains external.
"""

import hashlib
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

if __package__:
    from . import ligand_stage3_pairs as pairs
else:
    import ligand_stage3_pairs as pairs

BASE = pairs.base
PHASES = ("pilot", "confirmation")
PRIMARY = "retention_delta_pp"
OUTCOMES = ("initial_ratio_pct", PRIMARY, "endpoint_delta_mg_ml")
GATES = (
    *OUTCOMES,
    *pairs.GATES,
    "max_off_target_pct",
    "max_pressure_drop_bar",
    "max_leached_ligand_ppm",
    "max_hcp_ppm",
)
CONDITIONS = (
    "analyte_id",
    "assay_protocol",
    "rt_min",
    "planned_final_cycle",
    *pairs.ASSAY,
)
FIELDS = (
    "family",
    "phase",
    "block_id",
    "blind_id",
    "record_status",
    "review_ref",
    "failure_reason",
)
PHASE_REQUIREMENTS = (
    "pilot_report_ref",
    "approval_ref",
    "sample_size_ref",
    "freeze_ref",
    "policy_id",
)


def draft(family):
    return {
        "family": family,
        "materials": list(BASE.PAIRS[family]),
        "primary": PRIMARY,
        "status": "draft",
        "analysis": "paired_t_two_sided_95_all_required_v1",
        "expected_scope": None,
        "planned_confirmation_n": None,
        "locked_before_outcomes": False,
        **dict.fromkeys(PHASE_REQUIREMENTS),
        "conditions": dict.fromkeys(CONDITIONS),
        "cip_protocols": [None, None],
        "process": {
            "cip": [dict.fromkeys(pairs.CIP) for _ in BASE.PAIRS[family]],
            "feed_conc_mg_ml": None,
            "interim_cycle": None,
            "target_loaded_g": dict.fromkeys(BASE.TIMES[1:]),
        },
        "ledger_required": None,
        "currency": None,
        "limits": dict.fromkeys(GATES),
    }


def paired_interval(values):
    """Independent blocks, each contributing one contrast, with no technical replicates."""
    from scipy.stats import t

    n = len(values)
    if not n or not all(math.isfinite(v) for v in values):
        raise ValueError("Missing or nonfinite contrast")
    mean = statistics.mean(values)
    sd = statistics.stdev(values) if n > 1 else None
    interval = {"n": n, "mean": mean, "sample_sd": sd, "lower95": None, "upper95": None}
    if sd:
        h = float(t.ppf(0.975, n - 1)) * sd / math.sqrt(n)
        interval.update(lower95=mean - h, upper95=mean + h)
    return interval


def planning(sd, excess=5, half_width=5):
    """Primary endpoint sensitivity only. Conditional normal paired differences."""
    from scipy.integrate import quad
    from scipy.special import gammainc
    from scipy.stats import t

    if any(not math.isfinite(x) or x <= 0 for x in (sd, excess, half_width)):
        raise ValueError("Positive SD, excess and width required")
    precision = power_n = None
    for n in range(3, 10001):
        cv = t.ppf(0.975, n - 1)
        width = cv * sd / math.sqrt(n)
        # Integrate the conditional chi-square CDF to avoid an nct.sf warning in SciPy 1.13.
        # P((Z+shift)/sqrt(V/df)>cv), with independent Z normal and V chi-square.
        shift = math.sqrt(n) * excess / sd

        def integrand(z, a=(n - 1) / 2, scale=cv, delta=shift):
            return (
                math.exp(-z * z / 2)
                / math.sqrt(2 * math.pi)
                * gammainc(a, a * ((z + delta) / scale) ** 2)
            )

        power = quad(integrand, max(-12, -shift), 12, epsabs=1e-11, epsrel=1e-11)[0]
        power = min(1.0, max(0.0, power))
        if width <= half_width and not precision:
            precision = n
        if power >= 0.8 and not power_n:
            power_n = n
        if precision and power_n:
            return dict(
                sd_pp=sd,
                excess_over_threshold_pp=excess,
                half_width_pp=half_width,
                precision_n=precision,
                power80_n=power_n,
                joint_n=n,
                achieved_width_pp=float(width),
                primary_power=float(power),
                evidence="hypothetical_only",
            )
    raise ValueError("Planning range exceeded")


_present = pairs.present


def _process(spec, rows):
    """Match the plan even when a deviation is identical in every block."""
    process = spec.get("process")
    if not isinstance(process, dict) or set(process) != set(draft(spec["family"])["process"]):
        raise ValueError("Missing or unexpected process settings")
    cip = process["cip"]
    if (
        not isinstance(cip, list)
        or len(cip) != len(spec["materials"])
        or any(not isinstance(rec, dict) or set(rec) != set(pairs.CIP) for rec in cip)
    ):
        raise ValueError("Register cleaning conditions for each material")
    by_material = dict(zip(spec["materials"], cip, strict=True))
    loads = process["target_loaded_g"]
    if not isinstance(loads, dict) or set(loads) != set(BASE.TIMES[1:]):
        raise ValueError("Register target_loaded_g at each feed checkpoint")
    if type(process["interim_cycle"]) is not int:
        raise ValueError("Register interim_cycle as an integer")
    for row in rows:
        point = row["timepoint"]
        if point == "baseline":
            continue
        if point == "interim" and row["cycle"] != process["interim_cycle"]:
            raise ValueError("Unregistered interim_cycle")
        planned = by_material[row["material"]]
        for key in pairs.CIP:
            if isinstance(row[key], str):
                if not _present(planned[key]) or planned[key] != row[key]:
                    raise ValueError(f"Unregistered {key}")
            elif BASE.number(planned, key) != row[key]:
                raise ValueError(f"Unregistered {key}")
        if row["arm"] == "feed":
            if BASE.number(process, "feed_conc_mg_ml") != row["feed_conc_mg_ml"]:
                raise ValueError("Unregistered feed_conc_mg_ml")
            if BASE.number(loads, point) != BASE.number(row, "target_loaded_g"):
                raise ValueError(f"Unregistered target_loaded_g at {point}")


def _limits(spec, n, blocks, rows):
    family = spec["family"]
    for k in ("primary", "analysis", "materials"):
        if spec.get(k) != draft(family)[k]:
            raise ValueError(f"Different registered {k}")
    if (
        spec.get("status") != "locked"
        or spec.get("locked_before_outcomes") is not True
        or not all(_present(spec.get(k)) for k in PHASE_REQUIREMENTS)
    ):
        raise ValueError("Unverified specification or missing references")
    if (
        type(spec.get("planned_confirmation_n")) is not int
        or n < 3
        or (n != spec["planned_confirmation_n"])
    ):
        raise ValueError("Confirmation count differs from plan or falls below three")
    _process(spec, rows)
    if type(spec.get("ledger_required")) is not bool:
        raise ValueError("Register ledger_required explicitly")
    if (spec["ledger_required"] or any(b["economics"] for b in blocks)) and not _present(
        spec.get("currency")
    ):
        raise ValueError("Missing registered currency")
    limits = spec["limits"]
    if set(limits) != set(GATES):
        raise ValueError("Missing or unexpected thresholds")
    for k, v in limits.items():
        if type(v) not in (int, float) or not math.isfinite(v) or v < 0:
            raise ValueError(f"Invalid {k}")
        if (k in pairs.GATES or k == "initial_ratio_pct") and v == 0:
            raise ValueError(f"Invalid {k}")
        if k.endswith("_pct") and k != "initial_ratio_pct" and v > 100:
            raise ValueError(f"Invalid {k}")
    for block in blocks:
        if (
            spec["expected_scope"] != block["scope"]
            or spec["cip_protocols"] != block["arms"]["feed"]["cip_protocols"]
        ):
            raise ValueError("Unregistered process comparison")
        cost = block["economics"]
        if cost and (
            cost["policy_id"] != spec["policy_id"]
            or cost["currency"] != spec["currency"]
            or any(float(cost[k]) != limits[k] for k in pairs.GATES)
        ):
            raise ValueError("Ledger does not use the locked currency, policy or thresholds")
    for r in rows:
        for k in CONDITIONS:
            expected = spec["conditions"].get(k)
            if expected is None or (
                str(expected) != str(r[k])
                if isinstance(r[k], str)
                else BASE.number({"v": expected}, "v") != r[k]
            ):
                raise ValueError(f"Unregistered {k}")
    return limits


def _contrasts(block):
    points = block["arms"]["feed"]["timepoints"]
    x, y = points["baseline"]["dbc10_mg_ml"]
    end = points["endpoint"]
    return {
        "block_id": block["block_id"],
        "initial_ratio_pct": 100 * y / x,
        PRIMARY: end["retention_delta_pp"],
        "endpoint_delta_mg_ml": end["dbc10_delta_mg_ml"],
        "endpoint_dbc10_mg_ml": end["dbc10_mg_ml"],
        "feed_minus_buffer_delta_pp": block["contrasts"]["endpoint"][
            "feed_minus_buffer_retention_delta_pp"
        ],
    }


def _quality(block, limits):
    """Conservative: review both products at both post-baseline feed checks."""
    flags = []
    for point in BASE.TIMES[1:]:
        reads = block["arms"]["feed"]["timepoints"][point]
        for name in GATES[len(OUTCOMES) :]:
            field = name[4:]
            for i, x in enumerate(reads[field]):
                if x is None or (x < limits[name] if name.startswith("min_") else x > limits[name]):
                    flags.append(
                        {
                            "block": block["block_id"],
                            "timepoint": point,
                            "material": block["materials"][i],
                            "metric": field,
                            "observed": x,
                            "limit": limits[name],
                            "reason": "missing" if x is None else "outside_limit",
                        }
                    )
    if block["economics"]:
        for col in block["economics"]["columns"]:
            if col["qualified_cycles"] != col["cycles"]:
                flags.append({"column_id": col["column_id"], "reason": "nonqualifying_cycle"})
    return flags


def _register(registry, family):
    entries = {}
    blind = set()
    for r in registry:
        if any(not _present(r.get(k)) or r[k] != r[k].strip() for k in FIELDS[:-1]):
            raise ValueError("Incomplete block registry")
        if (
            r["family"] != family
            or r["phase"] not in PHASES
            or r["block_id"] in entries
            or r["blind_id"] in blind
        ):
            raise ValueError("Check family, blind ID and phase of each independent block")
        if r["record_status"] not in ("complete", "failed") or (
            _present(r.get("failure_reason")) != (r["record_status"] == "failed")
        ):
            raise ValueError("Every failure needs a reason, completed rows cannot be failures")
        entries[r["block_id"]] = r
        blind.add(r["blind_id"])
    if not entries:
        raise ValueError("No registered blocks")
    return entries


def review(observations, registry, spec, costs=None):
    """One family per file. Keep pilot separate. Any registered failure blocks adjudication."""
    family = spec["family"]
    if family not in BASE.PAIRS:
        raise ValueError("Unregistered commercial pair")
    entries = _register(registry, family)
    grouped = defaultdict(list)
    for s in observations:
        row = BASE.observation_row(s)
        if row["family"] != family or row["block_id"] not in entries:
            raise ValueError("Unregistered measurement")
        grouped[row["block_id"]].append(row)
    failures = [r for r in entries.values() if r["record_status"] == "failed"]
    missing = [k for k in entries if k not in grouped]
    audit = {
        "family": family,
        "registered": len(entries),
        "failures": failures,
        "blocks_without_data": missing,
        "release_authorized": False,
        "pilot_scope": "between columns conditional on lots / no lot-level inference",
    }
    if failures or missing:
        return {**audit, "status": "hold_incomplete_or_failed", "registry": registry}
    blocks = pairs.evaluate(observations, costs)
    sets = defaultdict(list)
    rows = [row for batch in grouped.values() for row in batch]
    BASE.same(rows, CONDITIONS)
    BASE.same([r for r in rows if r.get("feed_lot")], ["feed_conc_mg_ml"])
    for material in BASE.PAIRS[family]:
        BASE.same([r for r in rows if r["material"] == material and r["cycle"]], pairs.CIP)
    for point in BASE.TIMES:
        BASE.same([r for r in rows if r["timepoint"] == point], ["cycle"])
        if point != "baseline":
            loads = {
                BASE.number(r, "target_loaded_g")
                for r in rows
                if r["timepoint"] == point and r["arm"] == "feed"
            }
            if len(loads) != 1:
                raise ValueError("Inconsistent feed loading across blocks")
    for b in blocks:
        sets[entries[b["block_id"]]["phase"]].append(b)
    summaries = {}
    for phase, group in sets.items():
        data = [_contrasts(b) for b in group]
        summaries[phase] = {
            "pairs": data,
            "intervals": {k: paired_interval([d[k] for d in data]) for k in OUTCOMES},
        }
    report = {**audit, "phases": summaries, "registry": registry, "validated_blocks": blocks}
    if not sets["confirmation"]:
        return {**report, "status": "pilot_only" if len(sets["pilot"]) >= 3 else "feasibility_only"}
    if len(sets["pilot"]) < 3:
        raise ValueError("Confirmation requires the pilot records")
    seen = defaultdict(set)
    for phase in PHASES:
        for b in sets[phase]:
            batch = grouped[b["block_id"]]
            for key in ("resin_lot", "feed_lot"):
                values = {
                    (r["material"] if key == "resin_lot" else "", r[key])
                    for r in batch
                    if r.get(key)
                }
                if phase == "confirmation" and seen[key] & values:
                    raise ValueError(f"Confirmation reused {key}")
                seen[key].update(values)
    confirm = sets["confirmation"]
    limits = _limits(spec, len(confirm), confirm, rows)
    missing_ledger = spec["ledger_required"] and costs is None
    quality = []
    for block in confirm:
        flags = _quality(block, limits)
        quality.extend(flags)
        if flags and block["economics"] is not None:
            # A ledger tick cannot override measured QC. Keep the actual input in
            # the archive and withhold contradictory qualified yields and prices.
            block["economics"] = None
            block["economics_status"] = "withheld_quality"
        elif block["economics"] is not None:
            block["economics_status"] = "checked_against_plan"
        elif missing_ledger:
            block["economics_status"] = "missing_required_ledger"
    intervals = summaries["confirmation"]["intervals"]
    failed = [k for k, v in intervals.items() if v["lower95"] is None or v["lower95"] < limits[k]]
    return {
        **report,
        "missing_required_ledger": missing_ledger,
        "quality_flags": quality,
        "unsupported_limits": failed,
        "status": (
            "hold_quality"
            if quality
            else "hold_missing_ledger"
            if missing_ledger
            else "insufficient_interval_evidence"
            if failed
            else "meets_statistical_criteria_pending_review"
        ),
    }


def file_hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observations", type=Path)
    parser.add_argument("--costs", type=Path)
    parser.add_argument("--registry", type=Path)
    parser.add_argument("--spec", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if bool(args.registry) != bool(args.spec):
        parser.error("Use both --registry and --spec for stage 4")
    inputs = {k: v for k, v in vars(args).items() if v and k != "output"}
    hashes = {k: file_hash(v) for k, v in inputs.items()}
    raw = BASE.read(args.observations)
    costs = BASE.read(args.costs) if args.costs else None
    if args.registry:
        result = review(raw, BASE.read(args.registry), json.loads(args.spec.read_text()), costs)
    else:
        result = pairs.evaluate(raw, costs)
    if hashes != {k: file_hash(v) for k, v in inputs.items()}:
        raise ValueError("Input changed during analysis")
    payload = json.dumps(
        {"sha256": hashes, "result": result}, ensure_ascii=False, allow_nan=False, indent=2
    )
    with args.output.open("x", encoding="utf-8") as stream:
        stream.write(payload + "\n")


if __name__ == "__main__":
    main()
