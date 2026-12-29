import numpy as np
import pytest

from molecular_dynamics.database.frontier.c4.b1_review import audit


def test_do_not_join_replicas_or_infer_permission():
    item = dict(
        case="toy",
        decision="continuous_only",
        frames=3,
        failed=["primary"],
        fit=[0, 1],
        held_out=[2, 3, 4],
        valid_time=False,
        valid_population=False,
    )
    states = dict(role="diagnostics_only", protocol={"primary": {"core": 0.6}}, cases=[item])
    summary = {"toy": dict(decision="continuous_only", failed="primary", primary_failures="test")}
    data = {"toy_q": np.array([[-0.6, -0.7, 0], [0.6, 0.7, 0], [-2, 2, 0.6]])}
    cases, rows = audit.review(states, summary, data)
    assert [(r["left"], r["middle"], r["right"]) for r in rows] == [(2, 1, 0), (0, 1, 2), (1, 0, 2)]
    assert cases[0]["all_three"] == 0
    assert cases[0]["c4_action"] == "withhold"
    item["valid_time"] = True
    with pytest.raises(ValueError, match="permission"):
        audit.review(states, summary, data)


def test_reject_modified_snapshot():
    with pytest.raises(ValueError, match="SHA-256"):
        audit.checked(b"changed", audit.digest(b"original"))
