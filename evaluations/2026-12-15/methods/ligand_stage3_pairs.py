"""Matched commercial resin blocks, without pooling blocks or imputing project data.

Use evaluate(observation_rows, cost_rows=None) with mappings from ligand_stage3.read.
The observation template needs assay_conc_mg_ml on every row. Optional breakthrough_ml
and void_ml are a pair. The cost template needs feed_lot and cip_protocol on every row.
Required additional checks are described by ASSAY, CIP and FEED below.

For each product, change is measured against its own column baseline. The contrast
is the feed change minus the buffer change. Retention uses that same column's
baseline as denominator. Between products, all deltas are second minus first.
These are descriptive contrasts, without attribution of loss to a particular cause.
An approval reference identifies a document, without certifying its contents.
"""

import json
from collections import defaultdict
from decimal import Decimal, DecimalException

if __package__:
    from . import ligand_stage3 as base
else:
    import ligand_stage3 as base

ASSAY = (
    "format_subclass_light_chain bed_ml bed_height_cm assay_conc_mg_ml assay_pH assay_temp_C"
).split()
CIP = "cip_protocol cip_approval_ref agent concentration_M contact_min cip_pH cip_temp_C".split()
FEED = "feed_lot feed_conc_mg_ml target_loaded_g target_recovered_g purity_pct".split()
QUALITY = {
    "purity_pct": "purity_delta_pp",
    "off_target_pct": "off_target_delta_pp",
    "pressure_drop_bar": "pressure_drop_delta_bar",
    "leached_ligand_ppm": "leached_ligand_delta_ppm",
    "hcp_ppm": "hcp_delta_ppm",
}
GATES = ("min_dbc10_mg_ml", "min_recovery_pct", "min_purity_pct")
POLICY = ("policy_id", "currency", "planned_cycles", *GATES)
IDENTITY = ("family", "block_id", "column_id", "material", "resin_lot", "analyte_id")


def present(value):
    """Reject unresolved references in both the measured rows and the review plan."""
    return isinstance(value, str) and value.strip().casefold() not in {
        "",
        "null",
        "nan",
        "n/a",
        "na",
        "none",
        "unknown",
        "pending",
        "tbd",
        "待填",
        "待核",
        "待定",
    }


def _require(row, fields):
    for key in fields:
        if not row.get(key):
            raise ValueError(f"Missing {key}")


def _clean(rows, required):
    """A raw reference must identify a single record, e.g. a file plus row number."""
    refs = set()
    for raw in rows:
        row = {k: str(v).strip() if v is not None else "" for k, v in raw.items()}
        for key, value in row.items():
            if value and not present(value):
                raise ValueError(f"Missing {key}")
        _require(row, required)
        ref = row["raw_record_ref"]
        if ref in refs:
            raise ValueError(f"Reused raw_record_ref {ref}")
        refs.add(ref)
        yield row


def _check_observation(row):
    _require(row, ASSAY)
    if row["timepoint"] != "baseline":
        _require(row, CIP)
    if row["arm"] == "feed" and row["timepoint"] != "baseline":
        _require(row, FEED)
    elif any(row.get(k) for k in FEED):
        raise ValueError("Only post-baseline feed rows may report feed, recovery or purity")
    checked = base.observation_row(row)
    if checked.get("target_loaded_g"):
        checked["target_loaded_g"] = base.number(checked, "target_loaded_g")
    return checked


def _quality(point, pair):
    """Preserve optional single-product measurements, suppress unmatched deltas."""
    for key, delta in QUALITY.items():
        a, b = [base.number(r, key) if r.get(key) else None for r in pair]
        point[key] = [float(n) if n is not None else None for n in (a, b)]
        point[delta] = None if a is None or b is None else float(b - a)


def _contrasts(arms, rows, materials):
    cells = {(r["arm"], r["timepoint"], r["material"]): r for r in rows}
    result = {}
    for t in base.TIMES:
        feed_pair = [cells["feed", t, m] for m in materials]
        if t != "baseline":
            base.same(feed_pair, ["target_loaded_g"])
        changes, retention = {}, {}
        for arm in ("buffer", "feed"):
            pair = [cells[arm, t, m] for m in materials]
            baseline = [cells[arm, "baseline", m]["capacity"] for m in materials]
            changes[arm] = [r["capacity"] - b for r, b in zip(pair, baseline, strict=True)]
            retention[arm] = [100 * d / b for d, b in zip(changes[arm], baseline, strict=True)]
            _quality(arms[arm]["timepoints"][t], pair)
        if t == "baseline":
            continue
        point = {"cycle": feed_pair[0]["cycle"]}
        for arm, values in changes.items():
            point[f"{arm}_change_mg_ml"] = [float(x) for x in values]
        for metric, series, unit in (
            ("change", changes, "mg_ml"),
            ("retention", retention, "pp"),
        ):
            a, b = (x - y for x, y in zip(series["feed"], series["buffer"], strict=True))
            point[f"feed_minus_buffer_{metric}_{unit}"] = [float(a), float(b)]
            point[f"feed_minus_buffer_{metric}_delta_{unit}"] = float(b - a)
        result[t] = point
    return result


def _block(arms, rows):
    if set(arms) != {"buffer", "feed"}:
        raise ValueError("Each block requires both buffer and feed arms")
    base.same(rows, ASSAY)
    feed = arms["feed"]
    materials = feed["materials"]
    approvals = []
    for product in materials:
        product_rows = [r for r in rows if r["material"] == product]
        # Baselines may specify the planned protocol. Check any such entries too.
        for field in CIP:
            base.same([r for r in product_rows if r.get(field) not in (None, "")], [field])
        approvals.append(next(r["cip_approval_ref"] for r in product_rows if r["cycle"]))
    return {
        "family": feed["family"],
        "block_id": feed["block_id"],
        "scope": feed["scope"],
        "materials": materials,
        "cip_approval_refs": approvals,
        "direction": "second minus first",
        "arms": arms,
        "contrasts": _contrasts(arms, rows, materials),
        "economics": None,
        "economics_status": "not_supplied",
    }


def _join_costs(cost_rows, observations):
    """Link the entire ledger and require exact agreement at both feed checkpoints."""
    source = {r["raw_record_ref"]: (r["column_id"], r["cycle"]) for r in observations}
    checkpoints = {
        (r["column_id"], r["cycle"]): r for r in observations if r["arm"] == "feed" and r["cycle"]
    }
    columns = {c: r for (c, _), r in checkpoints.items()}
    fields = (*base.COST, "family", "material", "arm", "feed_lot", "cip_protocol")
    costs = list(_clean(cost_rows, fields))
    if {r["column_id"] for r in costs} != set(columns):
        raise ValueError("Ledger must cover exactly the observed feed columns")
    by_block = defaultdict(list)
    for r in costs:
        ref = columns[r["column_id"]]
        base.same([ref, r], (*IDENTITY, "feed_lot", "cip_protocol"))
        r["cycle"], r["planned_cycles"] = int(r["cycle"]), int(r["planned_cycles"])
        if r["planned_cycles"] != ref["planned_final_cycle"]:
            raise ValueError("Ledger horizon differs from observation plan")
        cell = (r["column_id"], r["cycle"])
        if source.get(r["raw_record_ref"], cell) != cell:
            raise ValueError("Reused raw_record_ref for a different observation")
        for key in GATES:
            r[key] = base.number(r, key)
        if cell in checkpoints:
            obs = checkpoints[cell]
            if base.number(r, "dbc10_mg_ml") != obs["capacity"]:
                raise ValueError("Checkpoint mismatch in dbc10_mg_ml")
            for key in ("target_loaded_g", "target_recovered_g", "purity_pct"):
                if base.number(r, key) != base.number(obs, key):
                    raise ValueError(f"Checkpoint mismatch in {key}")
        by_block[r["family"], r["block_id"]].append(r)
    return by_block


def _economics(rows, column_ids):
    base.same(rows, POLICY)
    summaries = {s["column_id"]: s for s in base.ledger(rows)}
    left, right = [summaries[c] for c in column_ids]
    loads = {}
    for row in rows:
        load = base.number(row, "target_loaded_g")
        if loads.setdefault(row["cycle"], load) != load:
            raise ValueError("Unmatched target_loaded_g at the same cycle")
    first = next(r for r in rows if r["column_id"] == column_ids[0] and r["cycle"] == 1)
    summary = {k: str(first[k]) for k in POLICY}
    summary["columns"] = [left, right]
    for key in ("total_cost", "qualified_target_g", "cost_per_qualified_g"):
        summary[f"{key}_delta"] = (
            None
            if left[key] is None or right[key] is None
            else str(Decimal(right[key]) - Decimal(left[key]))
        )
    return summary


def evaluate(observation_rows, cost_rows=None) -> list[dict]:
    """Return one JSON-ready result per complete (family, block_id), or raise ValueError.

    A block has four distinct columns and twelve observations. ASSAY is required
    throughout. CIP is required after baseline, fixed per product across both arms.
    Different product protocols are labeled material_plus_process. FEED is required
    only on the two post-baseline feed checkpoints per product. Loads match by cycle.
    Supplied ledgers must cover all feed columns and cycles under one policy per
    block, including failed cycles. Costs retain decimal precision as strings.
    """
    try:
        rows = list(_clean(observation_rows, ("raw_record_ref",)))
        arms, blocks = defaultdict(dict), defaultdict(list)
        for arm in base.observations(rows):
            arms[arm["family"], arm["block_id"]][arm["arm"]] = arm
        checked = [_check_observation(r) for r in rows]
        for r in checked:
            blocks[r["family"], r["block_id"]].append(r)
        costs = _join_costs(cost_rows, checked) if cost_rows is not None else None
        results = []
        for key, pair in arms.items():
            result = _block(pair, blocks[key])
            if costs is not None:
                result["economics"] = _economics(costs[key], pair["feed"]["column_ids"])
                result["economics_status"] = "provisional_without_locked_qc"
            results.append(result)
    except (DecimalException, OverflowError) as exc:
        raise ValueError("Numeric input outside supported range") from exc
    json.dumps(results, allow_nan=False)
    return results
