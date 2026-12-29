from molecular_dynamics.database.frontier.c4.readout import readout


def test_refuse_when_evidence_is_missing():
    for case in (
        ("villin", "history", 7),
        ("persistent", "history", 12),
        ("persistent", "conditional", 12, -1),
        ("double", "conditional", 25),
        ("triple", "galerkin", 15),
        ("double", "targeted", 12),
    ):
        result = readout(*case)
        assert result["decision"] == "withhold"
        assert result["q"] is None and result["m"] is None and result["unit"] is None


def test_release_only_verified_results():
    left, right = (readout("persistent", "history", 12, d) for d in (-1, 1))
    assert left["q"] < 0.4 and right["q"] > 0.6 and left["m"] > right["m"] > 0
    assert left["unit"] == "tick"
    assert readout("triple", "targeted", 15)["run"] == "C4-004"
    assert readout("double", "galerkin", 2)["q"] == 0
    assert readout("triple", "conditional", 18)["m"] == 0
