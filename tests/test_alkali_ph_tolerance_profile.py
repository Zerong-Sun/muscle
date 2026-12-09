"""Smoke tests for a matched-control pH sweep over the real frozen endpoint."""

import csv
import sys
import unittest
from importlib.util import find_spec
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "outputs/alkali-mac-training"
MODELS = WORK / "ephod-training/endpoint-round-2/frozen_endpoint_models.json"
VIEWS = WORK / "views"
HELD_OBSERVATION = "ob-0196406d16176ca69b2c4709"
BUFFER_OVERLAY = (
    WORK / "optimization-v2/threshold-audit/native-buffer-metadata/native_buffer_overlay.tsv"
)


@unittest.skipUnless(find_spec("numpy"), "Requires NumPy")
class MeasuredPhProfile(unittest.TestCase):
    def test_measured_total_threshold_respects_requested_weights_and_ph_gaps(self):
        sys.path.insert(0, str(ROOT / "datasets/alkaliprotein"))
        try:
            from integrity_scores import AXES
            from ph_tolerance_profile import observed_profile_batch
        finally:
            sys.path.pop(0)

        source = "https://example.org/total-panel"
        conditions = {"temperature_c": 25, "duration_h": 12, "buffer": "glycine"}
        spec = {
            "name": "activity",
            "axis": AXES[-1],
            "endpoint_id": "residual_activity",
            "unit": "percent",
            "reference": "matched untreated",
            "measurement_kind": "retained_fraction",
            "assay_protocol": "activity retest",
            "limit": "minimum",
            "threshold": 80,
        }
        base = {
            "case_id": "weighted",
            "construct_id": "test-protein",
            "sequence": "ACNGNRS",
            "source": source,
            "ph_panel_id": "main",
            "conditions": conditions,
            "ph_values": [8, 9, 10],
            "endpoint_thresholds": [spec],
            "weights": dict(zip(AXES, (0.025, 0.025, 0.025, 0.025, 0.90), strict=True)),
            "minimum_total_negative_score": -20,
        }

        def observed(ph, retention, suffix="", protocol="activity retest"):
            evidence_case = f"run-{ph}{suffix}"
            return {
                "case_id": evidence_case,
                "construct_id": "test-protein",
                "sequence": "ACNGNRS",
                "conditions": {**conditions, "condition_id": evidence_case, "ph": ph},
                "endpoints": [
                    {
                        **{
                            key: spec[key]
                            for key in (
                                "axis",
                                "endpoint_id",
                                "unit",
                                "reference",
                                "measurement_kind",
                            )
                        },
                        "condition_id": evidence_case,
                        "prediction": retention,
                        "calibration_status": "measured",
                        "support_status": "supported",
                        "provenance": {
                            "source": source,
                            "ph_panel_id": "main",
                            "assay_protocol": protocol,
                        },
                    }
                ],
            }

        rows = [observed(8, 100), observed(9, 50), observed(10, 95)]
        standard = {key: value for key, value in base.items() if key != "weights"}
        result, _ = observed_profile_batch(
            [
                base,
                {**standard, "case_id": "default-weighted"},
                {**base, "case_id": "skip-9", "ph_values": [8, 10]},
            ],
            rows,
        )
        narrow, broad, sparse = (p["total_score_threshold"] for p in result["profiles"])
        self.assertEqual(narrow["observed_brackets_ph"], [[8, 9], [9, 10]])
        self.assertEqual(
            narrow["grid_evidence"]["adjacent_crossings"],
            [
                {"ph": [8, 9], "from_status": "meets", "to_status": "below"},
                {"ph": [9, 10], "from_status": "below", "to_status": "meets"},
            ],
        )
        self.assertEqual(
            [p["status"] for p in narrow["observed_grid"]], ["meets", "below", "meets"]
        )
        self.assertEqual(
            narrow["observed_grid"][0]["evidence_cases"][0]["index"]["partial_score_bounds"][
                "known_weight_fraction"
            ],
            0.90,
        )
        self.assertEqual(broad["observed_brackets_ph"], [])
        self.assertEqual([p["status"] for p in broad["observed_grid"]], ["indeterminate"] * 3)
        self.assertEqual(broad["grid_evidence"]["status"], "all_evaluated_indeterminate")
        self.assertEqual(sparse["observed_brackets_ph"], [])
        self.assertEqual(sparse["observed_grid"][1]["evidence_cases"], [])

        # Opposite endpoints flank a requested point missing from the source.
        result, _ = observed_profile_batch([base], [rows[0], observed(10, 50)])
        total = result["profiles"][0]["total_score_threshold"]
        self.assertEqual(total["observed_brackets_ph"], [])
        self.assertEqual(total["observed_grid"][1]["status"], "indeterminate")
        self.assertEqual(total["grid_evidence"]["requested_ph_without_evaluation"], [9])
        self.assertEqual(total["grid_evidence"]["indeterminate_ph"], [])
        self.assertEqual(
            total["grid_evidence"]["brackets_with_unresolved_points"][0]["unevaluated_ph"], [9]
        )

        for mixed in (observed(9, 100, "-repeat"), observed(9, 50, "-unrelated", "another assay")):
            with self.subTest(case=mixed["case_id"]):
                result, _ = observed_profile_batch([base], [*rows, mixed])
                total = result["profiles"][0]["total_score_threshold"]
                self.assertEqual(total["observed_brackets_ph"], [])
                self.assertEqual(total["observed_grid"][1]["status"], "indeterminate")

    def test_total_score_boundary_and_floating_point_slop(self):
        sys.path.insert(0, str(ROOT / "datasets/alkaliprotein"))
        try:
            from ph_tolerance_profile import total_score_status
        finally:
            sys.path.pop(0)
        for lower, upper, closed, threshold, expected in (
            (-80, -10.080000000000002, True, -10.08, "indeterminate"),
            (-80, -10, True, -10, "indeterminate"),
            (-80, -10, False, -10, "below"),
            (-20, -10, True, -20, "meets"),
        ):
            with self.subTest(lower=lower, upper=upper, closed=closed):
                index = {
                    "negative_score": None,
                    "partial_score_bounds": {
                        "lower": lower,
                        "upper": upper,
                        "lower_inclusive": False,
                        "upper_inclusive": closed,
                    },
                }
                self.assertEqual(total_score_status(index, threshold), expected)
        self.assertEqual(total_score_status({"negative_score": 0}, 0), "meets")
        self.assertEqual(total_score_status({"negative_score": None}, 0), "indeterminate")

    def test_endpoints_keep_site_and_source_conditions_and_unqueried_ph(self):
        sys.path.insert(0, str(ROOT / "datasets/alkaliprotein"))
        try:
            from ph_tolerance_profile import observed_profile_batch
        finally:
            sys.path.pop(0)

        conditions = {"temperature_c": 25, "duration_h": 12, "buffer": "glycine"}
        source = "https://example.org/panel"
        binding = {
            "name": "function",
            "axis": "function_binding_or_activity",
            "endpoint_id": "relative_binding",
            "unit": "percent",
            "reference": "untreated reference",
            "measurement_kind": "raw",
            "assay_protocol": "SPR",
            "limit": "minimum",
            "threshold": 80,
        }
        chemical = {
            **binding,
            "name": "deamidation",
            "axis": "chemical_global_or_site",
            "endpoint_id": "site_deamidation",
            "reference": "modified peptide area",
            "assay_protocol": "LC-MS",
            "site": {"chain_id": "query", "start": 3, "end": 3},
            "limit": "maximum",
            "threshold": 5,
        }
        query = {
            "case_id": "observed",
            "construct_id": "protein",
            "chains": [{"chain_id": "query", "sequence": "ACNGNRS"}],
            "source": source,
            "ph_panel_id": "main",
            "conditions": conditions,
            "ph_values": [8, 9, 10],
            "endpoint_thresholds": [binding, chemical],
        }

        def measured(spec, case_id, **reading):
            entry = {
                key: spec[key]
                for key in ("axis", "endpoint_id", "unit", "reference", "measurement_kind")
            }
            return {
                **entry,
                "condition_id": case_id,
                "calibration_status": "measured",
                "support_status": "supported",
                "provenance": {
                    "source": source,
                    "ph_panel_id": "main",
                    "assay_protocol": spec["assay_protocol"],
                },
                **reading,
            }

        library = []
        for ph, binding_value in ((8, 94), (9, 80), (10, 75)):
            case_id = f"experiment-{ph}"
            entries = [measured(binding, case_id, prediction=binding_value)]
            site_fields = {"scope": "site", "site_id": "A:N3"}
            if ph != 9:
                entries.append(
                    measured(
                        chemical,
                        case_id,
                        **site_fields,
                        site={"chain_id": "A", "start": 3, "end": 3, "sequence": "N"},
                        observation_bounds={"upper": 5}
                        if ph == 8
                        else {
                            "lower": 5,
                            "lower_inclusive": False,
                        },
                    )
                )
            library.append(
                {
                    "case_id": case_id,
                    "construct_id": "protein",
                    "sequence": "ACNGNRS",
                    "conditions": {**conditions, "condition_id": case_id, "ph": ph},
                    "endpoints": entries,
                }
            )
        alternate = measured(
            chemical,
            "experiment-9",
            scope="site",
            site_id="A:N5",
            site={"chain_id": "A", "start": 5, "end": 5, "sequence": "N"},
            prediction=12,
        )
        library[1]["endpoints"].append(alternate)
        requests = [
            query,
            {**query, "case_id": "skip-intermediate", "ph_values": [8, 10]},
            {
                **query,
                "case_id": "different-buffer",
                "conditions": {**conditions, "buffer": "Tris"},
            },
            {
                **query,
                "case_id": "different-reference",
                "endpoint_thresholds": [
                    {**query["endpoint_thresholds"][0], "reference": "cold_held_control"}
                ],
            },
        ]
        result, risks = observed_profile_batch(requests, library)
        full, sparse, wrong_conditions, wrong_reference = result["profiles"]
        function, site = full["endpoints"]
        self.assertEqual(function["observed_brackets_ph"], [[9, 10]])
        self.assertEqual(site["observed_brackets_ph"], [])
        self.assertEqual(full["registered_grid_ph"], [8, 9, 10])
        self.assertEqual(function["registered_grid_ph"], [8, 9, 10])
        self.assertEqual(site["registered_grid_ph"], [8, 10])
        self.assertEqual([row["status"] for row in site["observed_grid"]], ["meets", "above"])
        self.assertEqual(sparse["endpoints"][0]["observed_brackets_ph"], [])
        self.assertEqual(wrong_conditions["registered_grid_ph"], [])
        (unmatched_endpoint,) = wrong_reference["endpoints"]
        self.assertEqual(wrong_reference["registered_grid_ph"], [8, 9, 10])
        self.assertEqual(unmatched_endpoint["registered_grid_ph"], [])
        self.assertEqual(unmatched_endpoint["grid_evidence"]["status"], "no_evaluated_points")
        self.assertEqual(len(risks), 3)
        self.assertNotIn("model_bundle_sha256", result)

        chain = {**query["chains"][0], "copy": 2}
        explicit = {**query, "chains": [chain]}
        result, risks = observed_profile_batch([explicit], library)
        self.assertEqual(result["profiles"][0]["registered_grid_ph"], [])
        self.assertEqual(risks, [])
        counted = [
            {
                **{key: value for key, value in row.items() if key != "sequence"},
                "chains": [{"chain_id": "A", "sequence": row["sequence"], "copy": 2}],
            }
            for row in library
        ]
        result, _ = observed_profile_batch([explicit], counted)
        self.assertEqual(result["profiles"][0]["endpoints"][0]["observed_brackets_ph"], [[9, 10]])

        capped_library = [
            {**row, "conditions": {**row["conditions"], "c_terminus": "amide"}} for row in library
        ]
        capped_chain = {**query["chains"][0], "termini": {"c": "amide"}}
        exact = {**query, "case_id": "c-amidated", "chains": [capped_chain]}
        free_chain = {**capped_chain, "termini": {"c": "free carboxyl"}}
        free = {**query, "case_id": "free-c-terminus", "chains": [free_chain]}
        result, _ = observed_profile_batch([query, exact, free], capped_library)
        self.assertEqual(
            [p["registered_grid_ph"] for p in result["profiles"]], [[], [8, 9, 10], []]
        )

    def test_candidate_fragment_mass_stays_visible_without_satisfying_site_thresholds(self):
        sys.path.insert(0, str(ROOT / "datasets/alkaliprotein"))
        try:
            from ph_tolerance_profile import observed_endpoint_matches, observed_profile_batch
        finally:
            sys.path.pop(0)

        source = "https://doi.org/10.1007/s10529-015-2014-y"
        assay = "LC-ESI-qTOF, source peak mass and relative peak abundance; no_DTT_reported"
        sequence = "SDPTASVNCAKKIVSDGNGM"
        observation_id = "gourbatsi-2016-s9-r5"
        conditions = {"temperature_c": 55, "duration_h": 168}
        assay_identity = {
            "axis": "physical_chain",
            "endpoint_id": "peptide_backbone_scission_mass_assignment",
            "unit": "Da",
            "reference": "observed intact synthetic-peptide standard, 1994 Da",
            "measurement_kind": "raw",
        }
        site_thresholds = []
        measurements = []
        boundaries = (("N-terminal", 1, 2, "SD"), ("C-terminal", 19, 20, "GM"))
        for name, first, last, residues in boundaries:
            position = {"chain_id": "A", "start": first, "end": last}
            site_thresholds.append(
                {
                    **assay_identity,
                    "name": name,
                    "site": position,
                    "assay_protocol": assay,
                    "limit": "maximum",
                    "threshold": 1800,
                }
            )
            measurements.append(
                {
                    **assay_identity,
                    "site": {**position, "sequence": residues},
                    "calibration_status": "measured",
                    "support_status": "supported",
                    "condition_id": observation_id,
                    "prediction": 1774,
                    "provenance": {
                        "source": source,
                        "source_observation_id": observation_id,
                        "ph_panel_id": "registered-fixture-panel",
                        "assay_protocol": assay,
                        "localization": "intact_fragment_mass_assignment",
                    },
                }
            )
        shared = {"construct_id": "gourbatsi2016-synthetic-hewl-I3P-peptide", "sequence": sequence}
        observed = {
            **shared,
            "case_id": observation_id,
            "conditions": {**conditions, "ph": 8.5, "condition_id": observation_id},
            "endpoints": measurements,
        }
        query = {
            **shared,
            "case_id": "observed-with-candidates",
            "source": source,
            "ph_panel_id": "registered-fixture-panel",
            "conditions": conditions,
            "ph_values": [8.5],
            "endpoint_thresholds": site_thresholds,
            "joint_required_endpoints": ["N-terminal", "C-terminal"],
        }
        result, (risk_report,) = observed_profile_batch([query], [observed])
        (profile,) = result["profiles"]
        self.assertEqual(profile["registered_grid_ph"], [8.5])
        self.assertEqual([item["observed_grid"] for item in profile["endpoints"]], [[], []])
        (joint,) = profile["joint_threshold"]["observed_grid"]
        self.assertEqual(joint["status"], "indeterminate")
        self.assertEqual(joint["evidence_cases"][0]["status"], "missing_measurements")
        self.assertEqual([item["prediction"] for item in risk_report["endpoints"]], [1774, 1774])

        gss_threshold = {
            "axis": "physical_chain",
            "endpoint_id": "cyclic_fragment_to_parent_reporter_eic_ratio",
            "unit": "percent",
            "reference": "uncleaved reporter EIC area",
            "measurement_kind": "raw",
            "assay_protocol": "LC-MS EIC",
            "site": {"chain_id": "query", "start": 490, "end": 491},
        }
        gss_observation = {
            **gss_threshold,
            "site": {**gss_threshold["site"], "chain_id": "A"},
            "endpoint_provenance": {"assay_protocol": "LC-MS EIC"},
            "status": "raw_observation_only",
            "site_localization_basis": "reporter_peptide",
            "prediction": 0.137510907,
        }
        self.assertTrue(observed_endpoint_matches(gss_observation, gss_threshold, {"A": "query"}))

    def test_joint_threshold_requires_paired_run_and_an_adjacent_ph_grid(self):
        sys.path.insert(0, str(ROOT / "datasets/alkaliprotein"))
        try:
            from ph_tolerance_profile import observed_profile_batch
        finally:
            sys.path.pop(0)

        conditions = {"temperature_c": 25, "duration_h": 1, "buffer": "glycine"}
        source = "https://example.org/joint-panel"
        function = {
            "name": "residual activity",
            "axis": "function_binding_or_activity",
            "endpoint_id": "residual_activity",
            "unit": "percent",
            "reference": "untreated activity",
            "measurement_kind": "retained_fraction",
            "assay_protocol": "activity retest",
            "limit": "minimum",
            "threshold": 80,
        }
        chain = {
            **function,
            "name": "intact chain",
            "axis": "physical_chain",
            "endpoint_id": "chain_retention",
            "reference": "untreated intact amount",
            "assay_protocol": "intact LC-MS",
            "threshold": 90,
        }
        request = {
            "case_id": "joint",
            "construct_id": "protein",
            "sequence": "ACNGNRS",
            "source": source,
            "ph_panel_id": "main",
            "conditions": conditions,
            "ph_values": [8, 9, 10],
            "endpoint_thresholds": [function, chain],
            "joint_required_endpoints": [function["name"], chain["name"]],
        }

        def recorded(case_id, ph, readings):
            return {
                "case_id": case_id,
                "construct_id": "protein",
                "sequence": "ACNGNRS",
                "conditions": {**conditions, "condition_id": case_id, "ph": ph},
                "endpoints": [
                    {
                        **{
                            key: spec[key]
                            for key in (
                                "axis",
                                "endpoint_id",
                                "unit",
                                "reference",
                                "measurement_kind",
                            )
                        },
                        "condition_id": case_id,
                        "calibration_status": "measured",
                        "support_status": "supported",
                        "prediction": value,
                        "provenance": {
                            "source": source,
                            "ph_panel_id": "main",
                            **({"run_id": run_id} if run_id is not None else {}),
                            "assay_protocol": spec["assay_protocol"],
                        },
                    }
                    for spec, value, run_id in readings
                ],
            }

        low_ph = recorded("low", 8, [(function, 92, "A"), (chain, 95, "A")])
        high_ph = recorded("high", 10, [(function, 85, "C"), (chain, 77, "C")])
        paired = recorded("paired", 9, [(function, 87, "B"), (chain, 82, "B")])
        conflicting = recorded("conflicting", 9, [(function, 87, "B-1"), (chain, 82, "B-2")])
        unlinked = recorded("unlinked", 9, [(function, 87, None), (chain, 82, None)])
        split = [
            recorded("function-only", 9, [(function, 87, "B")]),
            recorded("chain-only", 9, [(chain, 82, "B")]),
        ]

        result, _ = observed_profile_batch(
            [request, {**request, "case_id": "omit-middle", "ph_values": [8, 10]}],
            [low_ph, paired, high_ph],
        )
        full, sparse = (profile["joint_threshold"] for profile in result["profiles"])
        self.assertEqual(full["observed_brackets_ph"], [[8, 9]])
        self.assertEqual(
            full["observed_grid"][1]["evidence_cases"][0]["endpoint_statuses"],
            {
                "residual activity": "meets",
                "intact chain": "below",
            },
        )
        self.assertEqual(sparse["observed_brackets_ph"], [])

        for middle, expected in (
            ([conflicting], "mixed_source_context"),
            ([unlinked], "unlinked_measurement_context"),
            (split, "missing_measurements"),
        ):
            with self.subTest(expected=expected):
                result, _ = observed_profile_batch([request], [low_ph, *middle, high_ph])
                profile = result["profiles"][0]
                self.assertEqual(profile["endpoints"][1]["observed_brackets_ph"], [[8, 9]])
                joint = profile["joint_threshold"]
                self.assertEqual(joint["observed_brackets_ph"], [])
                self.assertEqual(joint["observed_grid"][1]["status"], "indeterminate")
                self.assertEqual(
                    {row["status"] for row in joint["observed_grid"][1]["evidence_cases"]},
                    {expected},
                )

        ceiling = {**function, "name": "maximum activity", "limit": "maximum", "threshold": 100}
        result, _ = observed_profile_batch(
            [
                {
                    **request,
                    "endpoint_thresholds": [function, ceiling],
                    "joint_required_endpoints": [function["name"], ceiling["name"]],
                }
            ],
            [unlinked],
        )
        (point,) = result["profiles"][0]["joint_threshold"]["observed_grid"]
        self.assertEqual(point["status"], "meets")
        low, high = [
            recorded(name, ph, [(function, value, name), (chain, 90, name)])
            for name, ph, value in (("low-recovery", 8, 95), ("high-recovery", 9, 40))
        ]
        for row, hours in ((low, 0), (high, 24)):
            for entry in row["endpoints"]:
                entry["provenance"]["readout_protocol"] = {"storage_after_neutralization_h": hours}
        initial = [
            {**spec, "readout_protocol": {"storage_after_neutralization_h": 0}}
            for spec in (function, chain)
        ]
        specified = {**request, "ph_values": [8, 9], "endpoint_thresholds": initial}
        result, _ = observed_profile_batch([specified], [low, high])
        activity, _ = result["profiles"][0]["endpoints"]
        self.assertEqual(activity["registered_grid_ph"], [8])
        self.assertEqual(activity["observed_brackets_ph"], [])
        self.assertEqual(activity["grid_evidence"]["requested_ph_without_evaluation"], [9])

        low["endpoints"][1]["provenance"]["readout_protocol"]["storage_after_neutralization_h"] = 24
        initial[1]["readout_protocol"]["storage_after_neutralization_h"] = 24
        result, _ = observed_profile_batch([specified], [low, high])
        joint_at_8 = result["profiles"][0]["joint_threshold"]["observed_grid"][0]
        self.assertEqual(joint_at_8["evidence_cases"][0]["status"], "mixed_recovery_context")

        for row in unlinked["endpoints"]:
            row["provenance"]["sample_id"] = "same-exposed-aliquot"
        result, _ = observed_profile_batch([request], [low_ph, unlinked, high_ph])
        joint = result["profiles"][0]["joint_threshold"]
        self.assertEqual(joint["observed_brackets_ph"], [[8, 9]])


@unittest.skipUnless(MODELS.is_file() and find_spec("numpy"), "Requires the local frozen models")
class PhProfileSmoke(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(ROOT / "datasets/alkaliprotein"))
        try:
            from ph_tolerance_profile import profile_batch, threshold_summary
            from predict_integrity_endpoints import predict_batch
        finally:
            sys.path.pop(0)
        cls.profile_batch = staticmethod(profile_batch)
        cls.predict_batch = staticmethod(predict_batch)
        cls.threshold_summary = staticmethod(threshold_summary)
        with (VIEWS / "observations.csv").open(encoding="utf-8", newline="") as stream:
            cls.row = next(
                r for r in csv.DictReader(stream) if r["observation_id"] == HELD_OBSERVATION
            )

    def request(self):
        fields = (
            "task_id",
            "domain",
            "unit",
            "denominator",
            "construct_id",
            "exposure_id",
            "readout_id",
        )
        return {
            **{field: self.row[field] for field in fields},
            "case_id": "development-held-row",
            "ph_values": [14, 12, 11],
            "activity_threshold_percent": 50,
        }

    def test_frozen_assay_preserves_exact_context_and_abstains_outside_range(self):
        request = self.request()
        profile, risks = self.profile_batch([request], MODELS, VIEWS)
        result = profile["profiles"][0]
        exact = self.predict_batch([request], MODELS, VIEWS)["cases"][0]["endpoint"]
        self.assertEqual(result["fixed_exposure"]["duration_h"], 1)
        self.assertEqual(result["fixed_exposure"]["temperature_c"], 30)
        self.assertEqual(result["assay"]["readout_id"], request["readout_id"])
        self.assertEqual([p["ph"] for p in result["points"]], [11, 12, 14])
        self.assertEqual(result["points"][1]["endpoint"]["prediction"], exact["prediction"])
        self.assertIsNotNone(result["points"][0]["endpoint"]["prediction"])
        self.assertIsNone(result["points"][2]["endpoint"]["prediction"])
        self.assertEqual(result["threshold"]["status"], "no_calibrated_curve")
        self.assertIsNone(result["threshold"]["brackets_ph"])
        self.assertEqual(len(risks), 3)
        self.assertTrue(all(r["indices"]["total"]["negative_score"] is None for r in risks))

    @unittest.skipUnless(BUFFER_OVERLAY.is_file(), "Requires the reviewed native buffer metadata")
    def test_recorded_buffer_carries_to_shifted_ph_for_coverage(self):
        with (VIEWS / "observations.csv").open(encoding="utf-8", newline="") as stream:
            row = next(
                record
                for record in csv.DictReader(stream)
                if record["observation_id"] == "ob-173d06a9aac5b7999a6af94c"
            )
        request = {
            **self.request(),
            **{field: row[field] for field in ("construct_id", "exposure_id", "readout_id")},
            "ph_values": [9, 10, 10.5],
        }
        report, _ = self.profile_batch([request], MODELS, VIEWS)
        (profile,) = report["profiles"]
        self.assertEqual(profile["threshold"]["status"], "no_calibrated_curve")
        self.assertEqual([point["ph"] for point in profile["points"]], [9, 10, 10.5])
        for point in profile["points"]:
            with self.subTest(ph=point["ph"]):
                endpoint = point["endpoint"]
                self.assertEqual(endpoint["calibration_status"], "not_calibrated_for_external_use")
                formulation = endpoint["support"]["reviewed_formulation_support"]
                self.assertEqual(formulation["query_buffer_name"], "phosphate")
                self.assertEqual(formulation["query_reported_exposure_buffer_molar"], 0.01)
                joint = formulation["also_same_readout_and_denominator"]
                self.assertEqual(joint["training_observations"], 16)
                self.assertEqual(joint["observations_at_query_ph"], 4)

    def test_poly_aspartate_never_inherits_the_condition_fallback(self):
        request = self.request()
        request.pop("construct_id")
        request.update(case_id="poly-asp", sequence="D" * 24)
        profile, _ = self.profile_batch([request], MODELS, VIEWS)
        points = profile["profiles"][0]["points"]
        self.assertTrue(all(p["endpoint"]["support_status"] == "out_of_domain" for p in points))
        self.assertTrue(all(p["endpoint"]["prediction"] is None for p in points))
        self.assertTrue(
            all(p["negative_indices"]["physicochemical"]["negative_score"] is None for p in points)
        )
        self.assertEqual(
            {(r["start"], r["end"]) for r in points[0]["sequence_annotations"]}, {(1, 24)}
        )

    def test_control_readout_cannot_be_omitted(self):
        request = self.request()
        request.pop("readout_id")
        with self.assertRaisesRegex(ValueError, "readout_id"):
            self.profile_batch([request], MODELS, VIEWS)

    def test_measured_grid_requires_matching_readout_and_adjacent_source_points(self):
        sequence = "ACDENGKTLMRSVFY"
        fixed = {"temperature_c": 25, "duration_h": 1, "buffer": "glycine", "buffer_molar": 0.05}
        request = {
            "case_id": "new-enzyme",
            "task_id": "enzyme_residual_activity_after_alkali",
            "domain": "enzyme",
            "unit": "percent",
            "denominator": "same_construct_untreated",
            "readout_protocol": {"assay": "fixed retest", "assay_temperature_c": 30},
            "sequence": sequence,
            "exposure": fixed,
            "ph_values": [9, 9.5, 10, 10.5, 11],
            "activity_threshold_percent": 80,
        }
        library = []
        for ph, lower, upper, panel, buffer in (
            (8.5, 98, 101, "A", "glycine"),
            (9, 99, 101, "A", "glycine"),
            (10, 70, 80, "A", "glycine"),
            (10.5, 70, 75, "A", "Tris"),
            (11, 70, 75, "B", "glycine"),
        ):
            case_id = f"study-{ph}"
            library.append(
                {
                    "case_id": case_id,
                    "construct_id": "source-enzyme",
                    "sequence": sequence,
                    "conditions": {**fixed, "condition_id": case_id, "ph": ph, "buffer": buffer},
                    "endpoints": [
                        {
                            "axis": "function_binding_or_activity",
                            "endpoint_id": request["task_id"],
                            "unit": "percent",
                            "scope": "endpoint",
                            "reference": request["denominator"],
                            "support_status": "supported",
                            "calibration_status": "measured",
                            "condition_id": case_id,
                            "measurement_kind": "retained_fraction",
                            "observation_bounds": {
                                "lower": lower,
                                "upper": upper,
                                "upper_inclusive": False,
                            },
                            "provenance": {
                                "source": "study",
                                "assay_protocol": "fixed retest",
                                "readout_protocol": request["readout_protocol"],
                                "ph_panel_id": panel,
                            },
                        }
                    ],
                }
            )
        result, risks = self.profile_batch([request], MODELS, VIEWS, evidence_library=library)
        (profile,) = result["profiles"]
        panels = {panel["ph_panel_id"]: panel for panel in profile["measured_threshold_panels"]}
        self.assertEqual(panels["A"]["observed_brackets_ph"], [])
        self.assertEqual(panels["A"]["registered_grid_ph"], [8.5, 9, 10])
        self.assertEqual(panels["A"]["grid_evidence"]["registered_ph_not_requested"], [8.5])
        self.assertEqual(
            panels["A"]["grid_evidence"]["requested_ph_without_evaluation"], [9.5, 10.5, 11]
        )
        self.assertEqual(
            panels["A"]["grid_evidence"]["brackets_with_unresolved_points"],
            [
                {
                    "ph": [9, 10],
                    "from_status": "meets",
                    "to_status": "below",
                    "unevaluated_ph": [9.5],
                    "indeterminate_ph": [],
                }
            ],
        )
        self.assertEqual(panels["B"]["observed_brackets_ph"], [])
        self.assertEqual(panels["B"]["grid_evidence"]["status"], "all_evaluated_fail")
        self.assertIsNone(panels["B"]["grid_evidence"]["highest_evaluated_ph_meeting_threshold"])
        self.assertEqual(profile["threshold"]["status"], "no_calibrated_curve")
        self.assertIsNone(profile["threshold"]["brackets_ph"])
        self.assertTrue(all(point["endpoint"]["prediction"] is None for point in profile["points"]))
        self.assertEqual(
            profile["points"][3]["evidence_lookup"]["status"], "conditions_not_matched"
        )
        self.assertEqual(
            {risk["case_id"] for risk in risks if risk["case_id"].startswith("evidence:")},
            {"evidence:study-9", "evidence:study-10", "evidence:study-11"},
        )
        result, _ = self.profile_batch(
            [
                {**request, "ph_values": [9.25, 9.75]},
                {**request, "case_id": "adjacent-only", "ph_values": [9, 10]},
            ],
            MODELS,
            VIEWS,
            evidence_library=library,
        )
        untested, adjacent = result["profiles"]
        untested_panel = next(
            panel for panel in untested["measured_threshold_panels"] if panel["ph_panel_id"] == "A"
        )
        adjacent_panel = next(
            panel for panel in adjacent["measured_threshold_panels"] if panel["ph_panel_id"] == "A"
        )
        self.assertEqual(untested_panel["grid_evidence"]["status"], "no_evaluated_points")
        self.assertEqual(untested_panel["observed_grid"], [])
        self.assertEqual(
            untested_panel["grid_evidence"]["requested_ph_without_evaluation"], [9.25, 9.75]
        )
        self.assertEqual(adjacent_panel["observed_brackets_ph"], [[9, 10]])
        alternatives = [
            {
                **request,
                "case_id": "different-assay",
                "readout_protocol": {**request["readout_protocol"], "assay_temperature_c": 31},
            },
            {**request, "case_id": "different-material", "construct_id": "other-enzyme"},
            {**request, "case_id": "sparse-query", "ph_values": [8.5, 10]},
            {
                **request,
                "case_id": "explicit-source-method",
                "readout_protocol": {"source_reported_method": "fixed retest"},
            },
        ]
        result, _ = self.profile_batch(alternatives, MODELS, VIEWS, evidence_library=library)
        wrong_assay, wrong_material, sparse, explicit = result["profiles"]
        self.assertEqual(wrong_assay["measured_threshold_panels"], [])
        self.assertTrue(wrong_assay["points"][0]["evidence_lookup"]["matching_source_reports"])
        self.assertEqual(wrong_material["measured_threshold_panels"], [])
        self.assertEqual(
            wrong_material["points"][0]["evidence_lookup"]["matching_source_reports"], []
        )
        self.assertEqual(sparse["measured_threshold_panels"][0]["observed_brackets_ph"], [])
        self.assertEqual(explicit["measured_threshold_panels"], [])
        with_copy = {key: value for key, value in request.items() if key != "sequence"}
        with_copy["chains"] = [{"sequence": sequence, "role": "query", "copy": 2}]
        result, _ = self.profile_batch([with_copy], MODELS, VIEWS, evidence_library=library)
        (unknown_copies,) = result["profiles"]
        self.assertEqual(unknown_copies["measured_threshold_panels"], [])
        self.assertTrue(
            all(
                point["evidence_lookup"]["status"] == "chain_copy_number_not_matched"
                for point in unknown_copies["points"]
            )
        )
        capped_library = [
            {**row, "conditions": {**row["conditions"], "c_terminus": "amide"}} for row in library
        ]
        view_source = {**request, "evidence_case_id": "study-9"}
        exact = {
            **{key: value for key, value in request.items() if key != "sequence"},
            "case_id": "capped-activity",
            "chains": [{"sequence": sequence, "role": "query", "termini": {"c": "amide"}}],
        }
        result, _ = self.profile_batch(
            [view_source, exact], MODELS, VIEWS, evidence_library=capped_library
        )
        viewed, matched = result["profiles"]
        self.assertTrue(viewed["points"][0]["evidence_lookup"]["matching_source_reports"])
        self.assertEqual(viewed["measured_threshold_panels"], [])
        self.assertEqual(matched["measured_threshold_panels"], profile["measured_threshold_panels"])
        for entry in library:
            entry["endpoints"][0]["provenance"].pop("readout_protocol")
        result, _ = self.profile_batch([alternatives[-1]], MODELS, VIEWS, evidence_library=library)
        self.assertEqual(
            result["profiles"][0]["measured_threshold_panels"], profile["measured_threshold_panels"]
        )

    def test_calibrated_grid_uses_interval_bounds_and_keeps_ambiguous_points(self):
        points = [
            {
                "ph": ph,
                "endpoint": {
                    "prediction": (lo + hi) / 2,
                    "unit": "percent",
                    "model_id": "frozen",
                    "support": {},
                    "support_status": "supported",
                    "calibration_status": "calibrated",
                    "uncertainty": {
                        "scope": "simultaneous_ph_grid",
                        "calibration_sha256": "a" * 64,
                        "final_registration_sha256": "b" * 64,
                        "frozen_model_sha256": "c" * 64,
                        "independent_group_id": "assay-and-construct-group",
                        "grid_ph": [8, 9, 10, 11, 12],
                        "level": 0.9,
                        "lower": lo,
                        "upper": hi,
                    },
                },
            }
            for ph, lo, hi in [(8, 50, 70), (9, 30, 50), (10, 20, 49), (11, 55, 80), (12, 30, 42)]
        ]
        result = self.threshold_summary(points, 50)
        self.assertEqual(
            result["grid_status"], ["meets", "indeterminate", "below", "meets", "below"]
        )
        self.assertEqual(result["brackets_ph"], [[10, 11], [11, 12]])
        self.assertEqual(result["grid_evidence"]["highest_evaluated_ph_meeting_threshold"], 11)
        self.assertEqual(result["grid_evidence"]["indeterminate_ph"], [9])
        self.assertEqual(result["grid_evidence"]["adjacent_crossings"][0]["from_status"], "below")
        self.assertEqual(
            result["grid_evidence"]["brackets_with_unresolved_points"][0]["indeterminate_ph"], [9]
        )
        self.assertEqual(result["simultaneous_coverage_level"], 0.9)

        for field, value in (
            ("scope", "pointwise"),
            ("grid_ph", [8, 10, 11, 12]),
            ("lower", None),
            ("final_registration_sha256", "d" * 64),
            ("independent_group_id", "unrelated-group"),
        ):
            with self.subTest(field=field):
                interval = points[0]["endpoint"]["uncertainty"]
                original = interval[field]
                interval[field] = value
                self.assertEqual(
                    self.threshold_summary(points, 50)["status"], "no_calibrated_curve"
                )
                interval[field] = original


@unittest.skipUnless(find_spec("numpy"), "Requires NumPy")
class AmbiguousReporterSweep(unittest.TestCase):
    def test_repeated_reporter_peptide_does_not_create_a_site_threshold_crossing(self):
        sys.path.insert(0, str(ROOT / "datasets/alkaliprotein"))
        try:
            from ph_tolerance_profile import observed_profile_batch
        finally:
            sys.path.pop(0)

        source = "https://example.org/repeated-peptide-panel"
        panel, assay = "ph-comparison", "LC-MS/MS"
        shared = {"construct_id": "repeat", "sequence": "ACDPNVKMLFESGKACDPNVK"}
        fixed = {"temperature_c": 25, "duration_h": 1, "buffer": "sodium phosphate"}
        site = {"chain_id": "A", "start": 3, "end": 4}
        identity = {
            "axis": "chemical_global_or_site",
            "endpoint_id": "delta_cleavage",
            "unit": "percentage_points",
            "reference": "stressed minus control cleavage",
            "measurement_kind": "raw",
        }
        measured = []
        for ph, value in ((8.5, 2), (9.5, 20)):
            sample = f"sample-{ph}"
            measured.append(
                {
                    **shared,
                    "case_id": sample,
                    "conditions": {**fixed, "condition_id": sample, "ph": ph},
                    "endpoints": [
                        {
                            **identity,
                            "scope": "site",
                            "site_id": "A:D3-P4",
                            "site": {**site, "sequence": "DP"},
                            "calibration_status": "measured",
                            "support_status": "supported",
                            "condition_id": sample,
                            "prediction": value,
                            "site_damage_delta": True,
                            "provenance": {
                                "source": source,
                                "ph_panel_id": panel,
                                "assay_protocol": assay,
                                "site_anchor": {
                                    "chain_id": "A",
                                    "peptide_start": 1,
                                    "peptide_sequence": "ACDPNVK",
                                    "site_start_in_peptide": 3,
                                    "site_end_in_peptide": 4,
                                },
                            },
                        }
                    ],
                }
            )
        query = {
            **shared,
            "case_id": "observed-repeated-peptide",
            "source": source,
            "ph_panel_id": panel,
            "conditions": fixed,
            "ph_values": [8.5, 9.5],
            "endpoint_thresholds": [
                {
                    **identity,
                    "name": "cleavage",
                    "site": site,
                    "threshold": 10,
                    "limit": "maximum",
                    "assay_protocol": assay,
                }
            ],
        }
        result, risks = observed_profile_batch([query], measured)
        (profile,) = result["profiles"]
        self.assertEqual(profile["registered_grid_ph"], [8.5, 9.5])
        (threshold,) = profile["endpoints"]
        self.assertEqual(threshold["observed_grid"], [])
        self.assertEqual(threshold["observed_brackets_ph"], [])
        self.assertEqual([risk["endpoints"][0]["prediction"] for risk in risks], [2, 20])


if __name__ == "__main__":
    unittest.main()
