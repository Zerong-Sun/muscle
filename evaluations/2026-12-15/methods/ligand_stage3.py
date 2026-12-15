"""Audit commercial resin comparisons. No project measurements are imputed."""

import argparse
import csv
import json
import warnings
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "evidence/legacy.csv"
OUT = ROOT / "recomputed"
PAIRS = {
    "A": ("MabSelect SuRe LX", "MabSelect PrismA"),
    "G": ("POROS MabCapture G Select", "NMab ProtG"),
    "L": ("Capto L", "MabSelect VL"),
}
TIMES = ("baseline", "interim", "endpoint")
OBS = (
    "block_id column_id resin_lot analyte_id assay_lot format_subclass_light_chain feed_lot "
    "feed_conc_mg_ml bed_ml bed_height_cm assay_protocol rt_min breakthrough_pct assay_pH "
    "assay_temp_C cip_protocol cip_approval_ref agent concentration_M contact_min cip_pH "
    "cip_temp_C planned_final_cycle cycle dbc10_mg_ml target_loaded_g target_recovered_g "
    "purity_pct off_target_pct pressure_drop_bar leached_ligand_ppm hcp_ppm raw_record_ref"
).split()
COST = (
    "block_id column_id resin_lot analyte_id policy_id currency planned_cycles "
    "min_dbc10_mg_ml min_recovery_pct min_purity_pct cycle dbc10_mg_ml "
    "target_loaded_g target_recovered_g purity_pct other_qc_pass resin_cost "
    "cleaning_cost downtime_cost raw_record_ref"
).split()


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not fields:
            raise ValueError("Missing or duplicate headers")
        rows = list(reader)
        if not rows or any(None in r or None in r.values() for r in rows):
            raise ValueError("Empty file or malformed row")
        return rows


def number(row, key, *, positive=False, percent=False):
    try:
        n = Decimal(str(row.get(key, "")))
    except InvalidOperation as exc:
        raise ValueError(key) from exc
    if not n.is_finite() or n < 0 or (positive and not n) or (percent and n > 100):
        raise ValueError(key)
    return n


def points(rows, study, family, readout, cycle, rt):
    """Return only a matching two-product contrast within one reported series."""
    selected = [r for r in rows if r["study"] == study and r["cycle"] == cycle]
    by_resin = {r["material"]: r for r in selected}
    if len(selected) != 2 or set(by_resin) != set(PAIRS[family]):
        raise ValueError(f"Missing or duplicate pair in {study}")
    a, b = (by_resin[name] for name in PAIRS[family])
    if any(not a[k] or a[k] != b[k] for k in ("analyte", "context", "url", "locator")):
        raise ValueError(f"Inconsistent source or assay in {study}")
    for r in (a, b):
        if (r["family"], r["readout"], r["rt_min"], r["qualifier"], r["upper"]) != (
            family,
            readout,
            rt,
            "point",
            "",
        ):
            raise ValueError(f"Incompatible reading in {study}")
    return a, b


def public_results(rows):
    # The archived rt_min for this series is the load RT. The separate assay RT is unknown.
    series = [points(rows, "A_lifetime", "A", "DBC10_mg_ml", i, "4") for i in ("1", "51", "100")]
    ref, alt = PAIRS["A"]
    values = {}
    for pos, name in enumerate((ref, alt)):
        readings = [r[pos] for r in series]
        if any(len({r[k] for r in readings}) != 1 for k in ("analyte", "context", "url")):
            raise ValueError("Changed assay across cycles")
        initial = number(readings[0], "value", positive=True)
        values[name] = {}
        for r in readings:
            dbc = number(r, "value")
            retained = 100 * dbc / initial
            if r["cycle"] != "1" and round(retained) != number(r, "reported_retention_pct"):
                raise ValueError("Check printed retention against raw values")
            values[name][r["cycle"]] = {
                "dbc10_mg_ml": float(dbc),
                "retained_pct": round(float(retained), 6),
            }

    def difference(cycle, key):
        return round(values[alt][cycle][key] - values[ref][cycle][key], 6)

    def contrast(study, family, readout, cycle, rt):
        a, b = points(rows, study, family, readout, cycle, rt)
        return float(number(b, "value") - number(a, "value"))

    start = difference("1", "dbc10_mg_ml")
    end = difference("100", "dbc10_mg_ml")
    return {
        "scope": "published commercial references only",
        "source_rows": len(rows),
        "direction": "second minus first within pair",
        "pairs": PAIRS,
        "A": {
            "conventional": values,
            "load_rt_min": 4,
            "assay_rt_min": None,
            "cycle_1_delta_mg_ml": start,
            "cycle_100_delta_mg_ml": end,
            "cycle_100_retention_delta_pp": difference("100", "retained_pct"),
            "difference_in_change_mg_ml": round(end - start, 6),
            "pcc_retention_delta_pp": contrast("A_pcc", "A", "relative_DBC10_pct", "100", "4"),
        },
        "G": {"delta_mg_ml": None, "reason": "unmatched RT, range versus bound, no common CIP"},
        "L": {
            "mAb_initial_delta_mg_ml": contrast("L_initial", "L", "DBC10_mg_ml", "", "6"),
            "accelerated_equivalent_80_retention_delta_pp": contrast(
                "L_equivalent", "L", "relative_DBC_pct", "80", ""
            ),
            "loaded_endpoint_delta_mg_ml": None,
        },
        "project_measurements": 0,
        "project_cost_per_qualified_g": None,
    }


def template(cost=False):
    for family, products in PAIRS.items():
        for material in products:
            for arm in ("feed",) if cost else ("buffer", "feed"):
                row = dict(family=family, material=material, arm=arm)
                if cost:
                    yield {**row, **dict.fromkeys(COST, "")}
                else:
                    for time in TIMES:
                        yield {**row, "timepoint": time, **dict.fromkeys(OBS, "")}


def same(rows, fields):
    """Numeric metadata are normalized before matching, IDs retain case and leading zeros."""
    for field in fields:
        if len({r.get(field) for r in rows}) > 1:
            raise ValueError(f"Unmatched {field}")


def measurement(row):
    """Accept a measured DBC10 or derive it from optional frontal-analysis inputs."""
    raw = ("assay_conc_mg_ml", "breakthrough_ml", "void_ml")
    baseline = row["timepoint"] == "baseline"
    if not any(row.get(k) for k in raw[1:]):
        return number(row, "dbc10_mg_ml", positive=baseline)
    conc = number(row, raw[0], positive=True)
    volume = number(row, raw[1]) - number(row, raw[2])
    if volume < 0 or (not volume and baseline):
        raise ValueError("Check breakthrough and void volumes")
    calculated = conc * volume / row["bed_ml"]
    if row.get("dbc10_mg_ml"):
        reported = number(row, "dbc10_mg_ml", positive=baseline)
        if calculated.quantize(reported) != reported:
            raise ValueError("Reported DBC10 differs from frontal analysis")
    return calculated


def observation_row(raw):
    r = {k: str(v).strip() if v is not None else "" for k, v in raw.items()}
    required = (
        "block_id column_id resin_lot analyte_id assay_lot assay_protocol "
        "raw_record_ref cycle planned_final_cycle"
    ).split()
    if r.get("material") not in PAIRS.get(r.get("family"), ()):
        raise ValueError("Unknown material or pair")
    if r.get("timepoint") not in TIMES or r.get("arm") not in ("buffer", "feed"):
        raise ValueError("Unknown timepoint or arm")
    if r["timepoint"] != "baseline":
        required.append("cip_protocol")
        if r["arm"] == "feed":
            required.append("feed_lot")
    for key in required:
        if not r.get(key):
            raise ValueError(f"Missing {key}")
    for k in ("cycle", "planned_final_cycle"):
        r[k] = int(r[k])
    for k in ("bed_ml", "rt_min", "breakthrough_pct"):
        r[k] = number(r, k, positive=True)
    if r["breakthrough_pct"] != 10:
        raise ValueError("Only DBC10 belongs in the paired capacity comparison")
    for k in (
        "bed_height_cm",
        "assay_conc_mg_ml",
        "feed_conc_mg_ml",
        "concentration_M",
        "contact_min",
        "assay_pH",
        "assay_temp_C",
        "cip_pH",
        "cip_temp_C",
    ):
        if r.get(k):
            r[k] = number(r, k, positive=not k.endswith(("_C", "_pH")))
        else:
            r[k] = None
    if r["arm"] == "buffer" and any(
        r.get(k) for k in ("feed_lot", "feed_conc_mg_ml", "target_loaded_g", "target_recovered_g")
    ):
        raise ValueError("Buffer cycles cannot include feed or product data")
    for key in (
        "purity_pct",
        "off_target_pct",
        "pressure_drop_bar",
        "leached_ligand_ppm",
        "hcp_ppm",
    ):
        if r.get(key):
            number(r, key, percent=key.endswith("_pct"))
    r["capacity"] = measurement(r)
    r["recovery"] = None
    if r.get("target_loaded_g") or r.get("target_recovered_g"):
        load = number(r, "target_loaded_g", positive=True)
        if r.get("target_recovered_g"):
            recovered = number(r, "target_recovered_g")
            if recovered > load:
                raise ValueError("Recovery above 100%, review mass balance")
            r["recovery"] = 100 * recovered / load
    return r


def cip_comparison(left, right):
    core = ("cip_protocol", "agent", "concentration_M", "contact_min")
    unresolved = False
    for a, b in zip(left[1:], right[1:], strict=True):
        for key in (*core, "cip_pH", "cip_temp_C"):
            x, y = a.get(key), b.get(key)
            if x in ("", None) or y in ("", None):
                unresolved |= key in core or x != y
            elif x != y:
                return "material_plus_process"
    return "cip_unresolved" if unresolved else "same_cip"


def observations(rows):
    """Pair only complete three-point trajectories from the same family, block and arm."""
    groups = defaultdict(dict)
    owners = {}
    blocks = defaultdict(list)
    lots = {}
    for raw in rows:
        r = observation_row(raw)
        block = (r["family"], r["block_id"])
        group = (*block, r["arm"])
        cell = (r["material"], r["timepoint"])
        owner = (*group, r["material"])
        if owners.setdefault(r["column_id"], owner) != owner:
            raise ValueError("Column reused across materials, arms or blocks")
        if lots.setdefault((*block, r["material"]), r["resin_lot"]) != r["resin_lot"]:
            raise ValueError("Changed resin lot for one product in a block")
        if cell in groups[group]:
            raise ValueError("Duplicate measurement in one block")
        groups[group][cell] = r
        blocks[block].append(r)
    if not groups:
        raise ValueError("No observations")
    for block_rows in blocks.values():
        same(
            block_rows,
            (
                "analyte_id",
                "assay_lot",
                "assay_protocol",
                "rt_min",
                "planned_final_cycle",
            ),
        )
        for key in (
            "assay_conc_mg_ml",
            "feed_lot",
            "feed_conc_mg_ml",
            "format_subclass_light_chain",
            "bed_height_cm",
            "assay_pH",
            "assay_temp_C",
        ):
            same([r for r in block_rows if r.get(key) not in (None, "")], [key])
        for t in TIMES:
            same([r for r in block_rows if r["timepoint"] == t], ["cycle"])

    results = []
    for (family, block_id, arm), cells in sorted(groups.items()):
        if len(cells) != 2 * len(TIMES):
            raise ValueError("Both products need baseline, interim and endpoint in each arm")
        left, right = ([cells[m, t] for t in TIMES] for m in PAIRS[family])
        for column in (left, right):
            same(column, ("column_id", "bed_ml"))
            base, middle, end = column
            if not (
                base["cycle"] == 0 < middle["cycle"] < end["cycle"] == end["planned_final_cycle"]
            ):
                raise ValueError("Check baseline, interim and planned endpoint cycles")
            same(column[1:], ("cip_protocol",))
            for key in ("agent", "concentration_M", "contact_min"):
                same([r for r in column[1:] if r.get(key)], [key])
            for r in column:
                r["retention"] = 100 * r["capacity"] / base["capacity"]
        comparison = {
            "family": family,
            "block_id": block_id,
            "arm": arm,
            "assay_lot": left[0]["assay_lot"],
            "analyte_id": left[0]["analyte_id"],
            "feed_lot": left[-1].get("feed_lot") or None,
            "scope": cip_comparison(left, right),
            "direction": "second minus first",
            "materials": list(PAIRS[family]),
            "column_ids": [left[0]["column_id"], right[0]["column_id"]],
            "cip_protocols": [left[-1]["cip_protocol"], right[-1]["cip_protocol"]],
            "timepoints": {},
        }
        for a, b in zip(left, right, strict=True):
            point = {"cycle": a["cycle"], "raw_records": [a["raw_record_ref"], b["raw_record_ref"]]}
            for key, label, unit in (
                ("capacity", "dbc10", "mg_ml"),
                ("retention", "retention", "pp"),
                ("recovery", "recovery", "pp"),
            ):
                x, y = a[key], b[key]
                point[label + ("_pct" if unit == "pp" else "_mg_ml")] = [
                    None if v is None else float(v) for v in (x, y)
                ]
                point[f"{label}_delta_{unit}"] = (
                    float(y - x) if x is not None and y is not None else None
                )
            comparison["timepoints"][a["timepoint"]] = point
        results.append(comparison)
    return results


def ledger(rows):
    """Calculate each loaded column separately. Never extrapolate from three checkpoints."""
    groups = defaultdict(list)
    for r in rows:
        if any(not str(r.get(k, "")).strip() for k in (*COST, "material", "family", "arm")):
            raise ValueError("Ledger requires complete records, including failed cycles")
        if r["arm"] != "feed" or r["material"] not in PAIRS.get(r["family"], ()):
            raise ValueError("Only loaded comparison columns can have product output")
        groups[r["column_id"]].append(r)
    if not groups:
        raise ValueError("No column data")
    results = []
    for column, batch in groups.items():
        info = batch[0]
        fixed = ("family", "material", *COST[: COST.index("cycle")])
        if any(len({r[k] for r in batch}) != 1 for k in fixed):
            raise ValueError("Mixed identity, currency or policy in column")
        batch.sort(key=lambda r: int(r["cycle"]))
        if len(batch) != int(info["planned_cycles"]) or any(
            int(r["cycle"]) != i for i, r in enumerate(batch, 1)
        ):
            raise ValueError("Require all cycles from 1, once each")
        min_dbc = number(info, "min_dbc10_mg_ml", positive=True)
        min_rec = number(info, "min_recovery_pct", positive=True, percent=True)
        min_pure = number(info, "min_purity_pct", positive=True, percent=True)
        cost = Decimal(0)
        qualified = Decimal(0)
        passed = 0
        for i, r in enumerate(batch, 1):
            charge = number(r, "resin_cost")
            if i > 1 and charge:
                raise ValueError("Charge full resin cost only in cycle 1")
            cost += charge + number(r, "cleaning_cost") + number(r, "downtime_cost")
            load = number(r, "target_loaded_g", positive=True)
            recovered = number(r, "target_recovered_g")
            purity = number(r, "purity_pct", percent=True)
            capacity = number(r, "dbc10_mg_ml")
            if recovered > load or r["other_qc_pass"] not in ("0", "1"):
                raise ValueError("Review mass balance or QC flag")
            if (
                capacity >= min_dbc
                and recovered * 100 >= min_rec * load
                and purity >= min_pure
                and r["other_qc_pass"] == "1"
            ):
                qualified += recovered
                passed += 1
        results.append(
            {
                "column_id": column,
                "material": info["material"],
                "currency": info["currency"],
                "cycles": len(batch),
                "qualified_cycles": passed,
                "total_cost": str(cost),
                "qualified_target_g": str(qualified),
                "cost_per_qualified_g": str(cost / qualified) if qualified else None,
            }
        )
    return results


def build():
    report = public_results(read(SOURCE))
    OUT.mkdir(parents=True, exist_ok=True)
    for filename, rows in (
        ("observation_template.csv", list(template())),
        ("cost_template.csv", list(template(cost=True))),
    ):
        path = OUT / filename
        try:
            handle = path.open("x", newline="", encoding="utf-8")
        except FileExistsError:
            if read(path) != rows:
                warnings.warn(f"Existing template preserved: {path}", stacklevel=2)
            continue
        with handle as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    (OUT / "public_comparison.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--ledger", type=Path, help="Read a completed cost ledger, print JSON only")
    group.add_argument("--observations", type=Path, help="Check paired column measurements")
    args = parser.parse_args()
    if args.ledger:
        result = ledger(read(args.ledger))
    elif args.observations:
        result = observations(read(args.observations))
    else:
        result = build()
    print(json.dumps(result, indent=2, allow_nan=False))
