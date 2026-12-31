import score41 as scoring
import trial41 as t
from test_hold40 import check_hashes, verify_domain  # noqa: E402


def test_only_three_changes():
    check_hashes(t.HERE, "protocol.sha256")
    original = (t.HERE.parent / "v40/trial40.py").read_text()
    expected = (
        original.replace("2026123140", "2026123141")
        .replace("it.step(4)", "it.step(1)")
        .replace("for d in tr.f.DOMAINS:", 'for d in ("1kwgA03",):')
    )
    assert expected == (t.HERE / "trial41.py").read_text()


def test_fresh_runs():
    verify_domain(t.HERE / "results", scoring.NAME, t.draws)


def test_repeatability():
    root = t.HERE / "results"
    rows, summary, cost = scoring.evaluate(root)
    for r, q in zip(summary, scoring.s.a.rows(root / "summary.csv"), strict=True):
        assert {k: str(v) for k, v in r.items()} == q
    for k in [0, 1]:
        side = [r for r in rows if r["arm"] and r["k"] == k]
        assert len(side) == 8
        count = sum(
            side[i]["strict_after_swap"] * side[i + 1]["strict_after_swap"] for i in (0, 2, 4, 6)
        )
        assert count == summary[k * 2 + 1]["pair_strict_after_swap"]


def test_diagnostics():
    from retention41 import diagnostics

    root = t.HERE / "results"
    rows = diagnostics(root)
    assert len(rows) == 12
    for r, q in zip(rows, scoring.s.a.rows(root / "diagnostics.csv"), strict=True):
        assert {k: str(v) for k, v in r.items()} == q
