"""Regressions for comparing fixed-grid pH tolerance without label imputation."""

import json
import sys
import unittest
from importlib.util import find_spec
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parents[1] / "datasets/alkaliprotein"


@unittest.skipUnless(find_spec("numpy"), "Requires the alkali training dependencies")
class CurveThresholds(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(SCRIPT_DIR))
        try:
            import audit_alkali_ph_thresholds as module
        finally:
            sys.path.pop(0)
        cls.module = module

    def test_uncertain_interval_is_not_imputed_at_its_center(self):
        points = [
            {"ph": 9, "lower": (80,), "upper": (100,), "prediction": (78,)},
            {"ph": 10, "lower": (45,), "upper": (55,), "prediction": (51,)},
            {"ph": 11, "lower": (0,), "upper": (40,), "prediction": (40,)},
        ]
        result = self.module.bracket_summary(points, 50)
        self.assertEqual(result["measured_grid_status"], ["meets", "indeterminate", "below"])
        bracket = result["measured_crossings"][0]
        self.assertEqual(bracket["ph"], [9, 11])
        self.assertEqual(bracket["ambiguous_interior_points"], 1)
        self.assertTrue(bracket["matched_by_prediction"])
        self.assertEqual(result["point_agreement"], {"correct": 2})

    def test_recognized_panel_never_pools_different_readouts_or_folds(self):
        review = json.loads(self.module.PANEL_REVIEWS.read_text())[1]
        base = dict.fromkeys(self.module.CURVE_FIELDS, "")
        base.update(
            source_id=review["source_id"],
            study_id=review["source_id"],
            construct_id="example",
            denominator="same_construct_untreated",
            exposure_temperature_c="37",
            exposure_duration_h="1",
            protocol_steps_json="[]",
        )
        rows = {}
        tests = {}
        for readout, fold, ph in (
            ("borate", "main", "8.5"),
            ("borate", "main", "9"),
            ("borate-NaOH", "main", "9.5"),
            ("borate-NaOH", "other", "10"),
        ):
            rows[ph] = {
                **base,
                "readout_id": readout,
                "exposure_ph": ph,
                "batch_id": f"bai2016_xyn11alc_37c_1h_ph{ph}_readout_ph8.5",
            }
            tests[ph] = "joint", fold
        curves, excluded = self.module.collect_curves(rows, tests, [review])
        self.assertEqual(len(curves), 1)
        self.assertEqual([p["ph"] for p in curves[0]["grid"]], [8.5, 9.0])
        self.assertEqual(excluded["one_pH_in_matched_protocol"], 2)
