"""A1 evaluator. Only inert, frozen data cross the submission boundary."""

from itertools import groupby

import numpy as np

LOW, HIGH = 0.77, 0.83  # nm, a dead band around the 0.8 nm contact definition
MIN_PAIRS, MIN_RECOVERY = 3, 0.8


def distances(xyz, pairs):
    i, j = pairs
    return np.linalg.norm(xyz[..., i, :] - xyz[..., j, :], axis=-1)


def geometry(x, sites):
    """Screen the observed C-alpha trace, allowing gaps in the residue map."""
    if x.shape != (len(sites), 3) or not np.isfinite(x).all():
        return False
    bonds = np.linalg.norm(np.diff(x, axis=0), axis=-1)[np.diff(sites) == 1]
    if not len(bonds) or bonds.min() < 0.27 or bonds.max() > 0.46:
        return False
    return bool(distances(x, np.triu_indices(len(x), 2)).min() > 0.25)


def signature(a, b, sites):
    i, j = np.triu_indices(len(a), 1)
    sites = np.asarray(sites)
    keep = (i >= 3) & (j < len(a) - 3) & (sites[j] - sites[i] >= 4)
    i, j = i[keep], j[keep]
    da = distances(a, (i, j))
    db = distances(b, (i, j))
    change = ((da <= LOW) & (db >= HIGH)) | ((db <= LOW) & (da >= HIGH))
    return np.asarray([i[change], j[change]], dtype=int)


def match(a, b, sites, pairs, x):
    """A geometric hit alone has no stability, weight or time interpretation."""
    if not geometry(x, sites):
        return "geometry"
    if pairs.shape[1] < MIN_PAIRS:
        return "insufficient_contacts"
    target = distances(b, pairs)
    d = distances(x, pairs)
    recovered = np.where(target <= LOW, d <= LOW, d >= HIGH)
    if recovered.mean() < MIN_RECOVERY:
        return "miss"
    core = np.triu_indices(len(a) - 6, 4)
    ref = distances(b[3:-3], core)
    before = np.mean(abs(distances(a[3:-3], core) - ref))
    after = np.mean(abs(distances(x[3:-3], core) - ref))
    return "geometry_hit" if after <= 0.5 * before else "off_target"


def revisits(a, b, sites, trace):
    """Control on ordered probes only. No physical clock is inferred."""
    pairs = signature(a, b, sites)
    states = []
    for frame in trace:
        if not geometry(frame, sites):
            return False
        if match(a, b, sites, pairs, frame) == "geometry_hit":
            states.append("B")
        elif match(b, a, sites, pairs, frame) == "geometry_hit":
            states.append("A")
        else:
            states.append("?")
    visits = []
    for state, group in groupby(enumerate(states), key=lambda item: item[1]):
        idx = [n for n, _ in group]
        if state != "?" and len(idx) >= 3:
            d = distances(trace[idx], pairs)
            if np.max(np.ptp(d, axis=0)) > 1e-5:
                visits.append(state)
    return "BAB" in "".join(visits)


def check_geometry():
    """Deterministic two-arm fixture with fixed adjacent bond lengths."""
    arm = np.arange(14) * 0.38

    def folded(angle, width=0.76):
        first = np.c_[arm, arm * 0, arm * 0]
        turn = [arm[-1], width / 2, 0]
        last = np.c_[arm[-1] - arm * np.cos(angle), arm * 0 + width, arm * np.sin(angle)]
        return np.vstack([first, turn, last])

    a, b = folded(0), folded(0.28)
    sites = np.arange(len(a))
    pairs = signature(a, b, sites)
    tail = a.copy()
    tail[:3, 0] = arm[3]
    tail[:3, 2] = arm[3] - arm[:3]
    collision = b.copy()
    collision[6] = collision[5]
    cases = [
        ("known_B", b, "geometry_hit"),
        ("tail_only", tail, "miss"),
        ("copy_A", a, "miss"),
        ("nearest_A", folded(0.015), "miss"),
        ("collision", collision, "geometry"),
        ("wrong_scale", b * 10, "geometry"),
    ]
    checks = {name: match(a, b, sites, pairs, x) == expect for name, x, expect in cases}
    smooth = np.array([folded(x) for x in np.linspace(0, 0.28, 30)])
    wobble = np.array([folded(0, 0.80 + 0.01 * (-1) ** k) for k in range(30)])
    trace = np.array([folded(x + k * 0.002) for x in (0, 0.28, 0, 0.28) for k in range(5)])
    checks.update(
        positive_revisit=revisits(a, b, sites, trace),
        smooth_passage=not revisits(a, b, sites, smooth),
        threshold_jitter=not revisits(a, b, sites, wobble),
        repeated=not revisits(a, b, sites, np.repeat(trace[::5], 5, axis=0)),
    )
    return checks


def validate_submission(split, rows):
    cases = {item["id"]: item for item in split["cases"]}
    if not isinstance(rows, list) or len(cases) != len(rows):
        raise ValueError("one row per case required; use null to abstain")
    for row in rows:
        if set(row) != {"id", "condition", "prediction_nm", "cost"}:
            raise ValueError("unexpected prediction fields")
        case = cases.pop(row["id"], None)
        if not case:
            raise ValueError("duplicate or unknown case")
        if row["condition"] != case["target"]:
            raise ValueError("condition mismatch")
        cost = row["cost"]
        if set(cost) != set(split["cost_fields"]):
            raise ValueError("missing cost fields")
        for field, value in cost.items():
            if value is None:
                continue
            if field == "currency":
                if not isinstance(value, str) or not value.strip():
                    raise ValueError("invalid currency")
            elif type(value) not in (float, int) or not np.isfinite(value) or value < 0:
                raise ValueError("invalid cost")
        if (cost["amount"] is None) != (cost["currency"] is None):
            raise ValueError("amount and currency must be paired")
        if row["prediction_nm"] is not None:
            x = np.asarray(row["prediction_nm"], dtype=float)
            shape = (len(case["a_nm"]), 3)
            if case["task"] == "path":
                shape = (case["length"], *shape)
            if x.shape != shape or not np.isfinite(x).all():
                raise ValueError("bad shape or values")
            if case["task"] == "path" and not np.allclose(
                x[[0, -1]], [case["a_nm"], case["b_nm"]], rtol=0, atol=1e-5
            ):
                raise ValueError("path endpoints changed")


def evaluate(split, truth, submissions):
    """Count abstentions and unsupported claims, never merge the two tasks."""
    validate_submission(split, submissions)
    cases = {item["id"]: item for item in split["cases"]}
    results = []
    for row in submissions:
        case, answer = cases[row["id"]], truth[row["id"]]
        a = np.asarray(case["a_nm"])
        prediction = row["prediction_nm"]
        result = dict(id=row["id"], task=case["task"], status="abstain", cost=row["cost"])
        if case["task"] == "path" and prediction is not None:
            x = np.asarray(prediction, dtype=float)
            expected = np.asarray(answer["frames"])
            if not all(geometry(frame, np.arange(len(a))) for frame in x):
                result["status"] = "geometry"
            else:
                ij = np.triu_indices(len(a), 4)
                delta = distances(x[1:-1], ij) - distances(expected[1:-1], ij)
                result.update(status="scored", interior_mae_nm=float(abs(delta).mean()))
        if case["task"] == "discovery":
            result["kind"] = answer["kind"]
            if prediction is not None:
                idx = np.array(answer["index"])
                status = match(
                    a[idx],
                    np.array(answer["b"]),
                    np.array(case["residue_ids"])[idx],
                    np.array(answer["pairs"], int),
                    np.asarray(prediction, float)[idx],
                )
                result["status"] = "false_positive" if answer["kind"] == "control" else status
        results.append(result)
    pos = [r for r in results if r.get("kind") == "positive"]
    neg = [r for r in results if r.get("kind") == "control"]
    paths = [r for r in results if r["task"] == "path"]
    hits = sum(r["status"] == "geometry_hit" for r in pos)
    fp = sum(r["status"] == "false_positive" for r in neg)
    return {
        "discovery": {
            "positive_n": len(pos),
            "control_n": len(neg),
            "geometry_hits": hits,
            "false_positives": fp,
            "within_fp_cap": fp == 0,
            "geometry_recall": hits / len(pos) if pos else None,
            "false_positive_rate": fp / len(neg) if neg else None,
            "abstentions": sum(r["status"] == "abstain" for r in pos + neg),
            "confirmed_recall": None,
            "first_confirmed_cost": None,
        },
        "path": {
            "n": len(paths),
            "scored": sum(r["status"] == "scored" for r in paths),
            "interior_mae_nm": {r["id"]: r.get("interior_mae_nm") for r in paths},
        },
        "rows": results,
    }
