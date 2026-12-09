"""Check source triage and inner/outer data separation for the optimizer."""

import json
import sys
import unittest
from importlib.util import find_spec
from pathlib import Path


@unittest.skipUnless(find_spec("numpy") and find_spec("scipy"), "Optimization dependencies needed")
class OptimizationGuards(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scripts = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"
        sys.path.insert(0, str(scripts))
        cls.addClassCleanup(sys.path.remove, str(scripts))
        import optimize_alkali_tolerance

        cls.runner = optimize_alkali_tolerance

    def test_reference_exclusion_intersection_covers_both_test_levels(self):
        reference = {
            "rows": [{"observation_id": label} for label in ("near_outer", "near_inner", "valid")],
            "excluded": {"outer": {"near_outer"}, "inner": {"near_inner"}},
        }
        outer = self.runner.without_related_references(reference, [{"observation_id": "outer"}])
        inner = self.runner.without_related_references(outer, [{"observation_id": "inner"}])
        self.assertEqual(inner["rows"], [{"observation_id": "valid"}])

    def test_same_study_assay_ph_can_differ_by_construct(self):
        for ph in (7.5, 8.0, 8.5):
            entry = {
                "study_id": "10.1186/s12896-016-0310-9",
                "readout_protocol_json": json.dumps(
                    {"protocol": f"DNS beechwood xylan at own optimal pH {ph} and 55 C for 10 min"}
                ),
            }
            self.assertEqual(self.runner.assay_values(entry), [ph, 55.0, 1 / 6])

    def test_inner_ensemble_requires_consistent_validation_improvement(self):
        first, second = self.runner.ROUND_RECIPES[2][:2]
        consistent = {"recipe": first, "inner_mae": 26, "inner_group_maes": [25, 28, 22, 29]}
        concentrated = {"recipe": second, "inner_mae": 21, "inner_group_maes": [8, 30, 18, 28]}
        incumbent = {"inner_mae": 28, "inner_group_maes": [27, 29, 25, 31]}
        self.assertEqual(
            self.runner.select_stable_alternatives([consistent, concentrated], incumbent),
            [concentrated, consistent],
        )
        concentrated["inner_group_maes"] = [1, 30, 26, 27]
        self.assertEqual(
            self.runner.select_stable_alternatives([consistent, concentrated], incumbent),
            [consistent],
        )


if __name__ == "__main__":
    unittest.main()
