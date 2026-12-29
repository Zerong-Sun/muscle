"""Independent contract checks for the v3 estimator, gates and simulator."""

import json
from copy import deepcopy

import numpy as np
import pytest
from c3_fit import fit_one
from c3_score import decide, decision, family, paired_scores, residual
from c3_shared import AGES, THRESHOLDS, VERSION
from c3_world import law, variants
from design import TEST, UNIT
from simulator import simulate


def sample():
    ctx, rates, cuts = law("memory_strong", 212, dev=True)
    ctx = list(map(list, ctx))
    unit = dict(
        id="u0020",
        sha256="0" * 64,
        source="train/u0020.npz",
        mode="joint",
        failed=[],
        cuts=cuts.tolist(),
        rates=rates.tolist(),
        residual=[[1, 0], [3, 2]],
    )
    return dict(
        schema=VERSION,
        valid_physical_time=False,
        unit=UNIT,
        ages=list(AGES),
        systems={"x": dict(contexts=ctx, trials=[unit])},
    )


def test_type_and_scope_rejections():
    doc = sample()
    valid = dict(group="x", repeat=0, entry=doc["systems"]["x"]["contexts"][0], age=0)
    for k, values in {
        "repeat": [True, False, -1, 1, 1.5],
        "group": ["alien", None, 1],
        "age": [False, None, -1, 1.5, "missing", np.nan, np.inf, 10, [], {}],
        "steps": [0, False, 2.1],
        "seed": [-1, False, 2.1],
        "entry": [1, "", None, [0, 1, -1, False], [1, 1, 1, 0]],
        "unit": ["ns", "ps"],
    }.items():
        for v in values:
            ans = simulate(doc, **{**valid, k: v})
            assert ans["mode"] == "abstain" and ans["waiting_time"] is None
    doc["valid_physical_time"] = True
    assert simulate(doc, **valid)["mode"] == "abstain"


def test_repeat_does_not_change_and_first_age_not_reset():
    doc = sample()
    ctx = doc["systems"]["x"]["contexts"]
    first = simulate(doc, "x", 0, ctx[0], 1, steps=9, seed=17)
    assert first["mode"] == "joint" and not first["valid_physical_time"]
    assert json.loads(json.dumps(first)) == first
    assert first["events"][0]["age"] == 1
    assert first == simulate(doc, "x", 0, ctx[0], 1, steps=9, seed=17)
    for a, b in zip(first["events"][:-1], first["events"][1:], strict=True):
        assert b["entry"][:2] == [a["next_state"], a["entry"][0]]
        assert b["age"] == 0 and b["elapsed"] > a["elapsed"]
    for idx, age in ((0, 3), (1, 1), (2, 8)):
        ans = simulate(doc, "x", 0, ctx[idx], age)
        assert ans["mode"] == "abstain" and ans["source"]["entry_index"] == idx


def test_released_exit_cannot_be_used_as_a_clock():
    doc = sample()
    item = doc["systems"]["x"]["trials"][0]
    item.update(mode="exit_only", failed=["tail"], exit=[[0, 1, 0]] * 24)
    ctx = doc["systems"]["x"]["contexts"][0]
    ans = simulate(doc, "x", 0, ctx, 0)
    assert ans["next_state"] == 1 and ans["waiting_time"] is None
    for age, steps in [(1, 1), (0, 2)]:
        assert simulate(doc, "x", 0, ctx, age, steps=steps)["mode"] == "abstain"
    item["mode"] = "abstain"
    assert simulate(doc, "x", 0, ctx, 0)["next_state"] is None


def test_survival_conditioning_on_both_sides_of_cut():
    # Exact midpoint empirical quantiles yield a KS distance of 1 / (2 * TEST).
    q = -np.log1p(-(np.arange(TEST) + 0.5) / TEST)
    for age in (1, 3, 8):
        cut = max(2 - age, 0)
        t = np.minimum(q / 0.25, cut) + np.maximum(q - 0.25 * cut, 0) / 2
        y = dict(cuts=np.array([2.0]), rates=np.array([[[0.0, 0.25], [0.0, 2.0]]]))
        raw = {f"t{age}": t, f"j{age}": np.ones(TEST, dtype=int)}
        errors = residual(y, raw, age)
        assert errors["exit"][0] == 0
        assert errors["cif"][0] == pytest.approx(0.5 / TEST)
        assert errors["survival"][0] == pytest.approx(0.5 / TEST)
        assert errors["tail"][0] <= 0.5 / TEST
        assert residual(y, {"t0": t, "j0": raw[f"j{age}"]}, 0)["cif"][0] > 0.1


@pytest.mark.parametrize("world", ["triple_strong", "memory_strong"])
def test_history_discovery_and_scarce_input(world):
    inputs = variants(world, 101, True)
    d = inputs["n1536"]
    y = fit_one(d, 3, 42)
    assert y["ok"] and y["choice"] == ("pooled" if world == "triple_strong" else "history")
    assert y["kind"] == "by_state"
    assert int(y["support"][0].min()) == 1536
    assert not fit_one(inputs["n2"], 3, 42)["ok"]
    sparse = deepcopy(d)
    sparse["dest"][0, :1536] = -1
    assert fit_one(sparse, 3, 42)["choice"] == "insufficient_events"
    with pytest.raises(ValueError, match="unexpected"):
        fit_one(dict(d, history=True), 3, 42)


def test_single_failure_is_not_hidden_by_group_mean():
    traits = dict.fromkeys(THRESHOLDS, 0.0)
    traits.update(ok=True, group="double/full", corr=np.nan)
    assert family("double/full") == family("outside/full")
    raw = [dict(**traits, id=f"u{i}", repeat=i) for i in range(24)]
    raw[1]["tail"] = 0.055
    raw[2]["exit_tv"] = 0.061
    scores = paired_scores(raw, 171)
    p = decide(raw, [dict(group="double/full", repeat=0, age=1, entry=0, fail="support")], scores)
    assert [r["mode"] for r in p["double/full"][:3]] == ["joint", "exit_only", "abstain"]
    assert not p["double/full"][0]["residual"]
    with pytest.raises(ValueError, match="incomplete"):
        paired_scores(raw[:-1], 171)


def test_exit_priority_and_no_evidence():
    assert decision(["history_gap", "joint"]) == "abstain"
    assert decision(["ck_tv"]) == "exit_only"
    assert decision(["insufficient_evidence"]) == "abstain"
    assert decision([]) == "joint"
