"""Transitive leakage checks before making any claim about independent evidence."""

from collections import defaultdict

from linkage import norm, verify


def parts(records, by_study):
    parent = list(range(len(records)))

    def root(n):
        while parent[n] != n:
            parent[n] = parent[parent[n]]
            n = parent[n]
        return n

    relation = {}
    keys = ["record_id", "block", "trajectory", "control_id", "physical_reading"]
    if by_study:
        keys.append("doi")
    for i, r in enumerate(records):
        for col in keys:
            value = norm(r.get(col, ""))
            if value:
                parent[root(i)] = root(relation.setdefault((col, value), i))
    return [root(i) for i in range(len(records))]


def forbidden_overlap(records, roles, by_study):
    groups = parts(records, by_study)
    return {i for i, s in zip(groups, roles, strict=True) if s == "train"} & {
        i for i, s in zip(groups, roles, strict=True) if s == "test"
    }


def assess(records):
    results = []
    for by_study, label in [(False, "unseen_parent"), (True, "unseen_study")]:
        tags = parts(records, by_study)
        elig = defaultdict(set)
        for i, r in zip(tags, records, strict=True):
            r[label + "_block"] = str(i)
            if r["admission"] in ("same_product_panel", "nc_fixed_process", "strict_target"):
                for signature in (r["signature"], r.get("secondary")):
                    if signature:
                        elig[signature].add(i)
        valid = {sig: groups for sig, groups in elig.items() if len(groups) > 1}
        verify(not valid, f"{label} now requires populated whole-group folds: {len(valid)}")
        for r in records:
            r[label + "_role"] = "not_evaluable" if r["admission"] != "excluded" else "excluded"
        results.append(
            dict(
                test=label,
                rows=len(tags),
                eligible_signatures=len(elig),
                max_disjoint_groups=max(map(len, elig.values()), default=0),
                folds=len(valid),
                validation_rows=0,
                conclusion="not_evaluable",
            )
        )
    return results


def safety_checks():
    checks = []
    for on in [False, True]:
        for field in ("record_id", "block", "trajectory", "control_id", "physical_reading", "doi"):
            r = [{field: "shared"}, {field: "shared"}]
            caught = bool(forbidden_overlap(r, ["train", "test"], on))
            verify(caught == (field != "doi" or on), "injection " + field)
            checks.append(
                dict(
                    test="unseen_study" if on else "unseen_parent",
                    edge=field,
                    detected=int(caught),
                    expected=int(field != "doi" or on),
                    passed=1,
                )
            )
        shared = [{"control_id": "X"}, {"control_id": "X", "block": "B"}, {"block": "B"}]
        verify(forbidden_overlap(shared, ["train", "bridge", "test"], on), "transitive")
        checks.append(
            dict(
                test="unseen_study" if on else "unseen_parent",
                edge="transitive",
                detected=1,
                expected=1,
                passed=1,
            )
        )
    return checks
