"""Smoke-test native endpoint inference against the local frozen development bundle."""

import csv
import json
import sys
import unittest
from hashlib import sha256
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "outputs/alkali-mac-training"
MODELS = WORK / "ephod-training/endpoint-round-2/frozen_endpoint_models.json"
VIEWS = WORK / "views"
BUFFER_OVERLAY = (
    WORK / "optimization-v2/threshold-audit/native-buffer-metadata/native_buffer_overlay.tsv"
)
PFTA_SEQUENCE = WORK / "optimization-v2/source-review/yang2004-pfta/PFTA_653aa_assay_construct.faa"


@unittest.skipUnless(
    MODELS.is_file() and find_spec("numpy"), "Local frozen models and NumPy are required"
)
class NativeEndpointSmoke(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(ROOT / "datasets/alkaliprotein"))
        try:
            from predict_integrity_endpoints import predict_batch
        finally:
            sys.path.pop(0)
        cls.predict = staticmethod(predict_batch)
        with (VIEWS / "observations.csv").open(encoding="utf-8", newline="") as stream:
            cls.rows = [row for row in csv.DictReader(stream) if row["model_eligible"] == "true"]

    def case(self, task):
        row = next(record for record in self.rows if record["task_id"] == task)
        fields = (
            "task_id",
            "domain",
            "unit",
            "denominator",
            "construct_id",
            "exposure_id",
            "readout_id",
        )
        return {field: row[field] for field in fields}

    def test_integrity_proxies_are_native_and_require_no_enzyme_input(self):
        thermal = self.case("reference_thermal_transition_shift_after_alkali")
        chemistry = self.case("insulin_other_related_substances_fraction")
        unavailable = {
            **thermal,
            "task_id": "igg_nr_cge_intact_delta",
            "unit": "percentage_point",
        }
        novel = {**thermal, "chains": [{"sequence": "ACDEFGHIK", "role": "query", "copy": 1}]}
        del novel["construct_id"]
        direct, chemical, missing, new = self.predict(
            [thermal, chemistry, unavailable, novel],
            MODELS,
            VIEWS,
        )["cases"]
        for result, axis in ((direct, "physical_shape"), (chemical, "chemical_global_or_site")):
            self.assertIsNotNone(result["endpoint"]["prediction"])
            self.assertEqual(result["endpoint"]["support_status"], "limited")
            self.assertEqual(
                result["endpoint"]["provenance"]["estimate_kind"], "observed_context_endpoint_prior"
            )
            self.assertIsNone(result["scorecard"][axis][0]["score"])
            self.assertIsNone(result["scorecard"]["application_indices"]["integrity"])
        self.assertIsNone(missing["endpoint"]["prediction"])
        self.assertEqual(missing["endpoint"]["support_status"], "unavailable")
        self.assertIsNone(new["endpoint"]["prediction"])

    def test_missing_embeddings_fall_back_only_within_exposure_support(self):
        enzyme = self.case("enzyme_residual_activity_after_alkali")
        novel_exposure = {key: value for key, value in enzyme.items() if key != "exposure_id"}
        requests = (
            ("ph", 14, "exposure_ph", "outside_training_range"),
            ("alkali_molar", 1, "exposure_alkali_molar", "not_supported_in_training"),
            ("cycles", 20, "exposure_cycles", "not_supported_in_training"),
        )
        outputs = self.predict(
            [
                enzyme,
                *({**novel_exposure, "exposure": {field: value}} for field, value, *_ in requests),
            ],
            MODELS,
            VIEWS,
        )["cases"]
        in_scope = outputs[0]["endpoint"]
        self.assertIsNotNone(in_scope["prediction"])
        self.assertEqual(in_scope["model_id"], "conditions")
        self.assertIn("esm35", in_scope["support"]["fallback"]["missing_blocks"])
        for result, (_, _, field, expected) in zip(outputs[1:], requests, strict=True):
            row = result["endpoint"]
            self.assertEqual(row["support_status"], "out_of_domain")
            self.assertEqual(row["support"]["exposure"][field], expected)
            self.assertIsNone(row["prediction"])

    def test_new_residual_activity_query_requires_sequence_or_recorded_construct(self):
        known = self.case("enzyme_residual_activity_after_alkali")
        unknown = {**known, "construct_id": "unrecorded-enzyme"}
        anonymous = {key: value for key, value in known.items() if key != "construct_id"}
        results = self.predict([known, unknown, anonymous], MODELS, VIEWS)["cases"]
        self.assertIsNotNone(results[0]["endpoint"]["prediction"])
        for result in results[1:]:
            endpoint = result["endpoint"]
            self.assertEqual(endpoint["support_status"], "unavailable")
            self.assertEqual(
                endpoint["support"]["reasons"], ["sequence_required_for_residual_activity"]
            )
            self.assertIsNone(endpoint["prediction"])
            self.assertNotIn("fallback", endpoint["support"])

    def test_declared_terminal_chemistry_cannot_reuse_the_frozen_construct_signature(self):
        known = self.case("enzyme_residual_activity_after_alkali")
        with (VIEWS / "constructs.csv").open(encoding="utf-8", newline="") as stream:
            construct = next(
                row
                for row in csv.DictReader(stream)
                if row["construct_id"] == known["construct_id"]
            )
        chains = [
            {
                "sequence": chain["sequence"],
                "role": chain["chain_role"],
                "copy": int(chain["copy_number"]) if chain["copy_number"] else None,
            }
            for chain in json.loads(construct["chains_json"])
        ]
        changed = [{**chain, "termini": {"c": "amide"}} for chain in chains]
        result = self.predict(
            [{**known, "chains": chains}, {**known, "chains": changed}], MODELS, VIEWS
        )
        control, queried = (row["endpoint"] for row in result["cases"])
        self.assertEqual(control["evidence_tier"], "A_observed_context")
        self.assertEqual(queried["support_status"], "out_of_domain")
        self.assertIsNone(queried["prediction"])
        self.assertIn(
            "chain_terminal_chemistry_not_in_frozen_signature", queried["support"]["reasons"]
        )

    @unittest.skipUnless(PFTA_SEQUENCE.is_file(), "The reviewed PFTA chain is required")
    def test_residual_chain_length_gate_applies_even_for_a_reviewed_retest(self):
        row = next(
            record for record in self.rows if record["readout_id"] == "rd-bea9478bb6fd12875c475c16"
        )
        sequence = "".join(PFTA_SEQUENCE.read_text(encoding="utf-8").splitlines()[1:])
        request = {
            **{key: row[key] for key in ("task_id", "domain", "unit", "denominator")},
            "chains": [{"chain_id": "test", "sequence": sequence, "role": "enzyme"}],
            "exposure": {"ph": 11, "temperature_c": 37, "duration_h": 24},
            "exposure_metadata": {"buffer": "Britton–Robinson", "buffer_molar": 0.1},
        }
        results = self.predict(
            [
                {**request, "readout_id": row["readout_id"]},
                {**request, "readout_protocol": json.loads(row["readout_protocol_json"])},
            ],
            MODELS,
            VIEWS,
        )["cases"]
        for result in results:
            endpoint = result["endpoint"]
            self.assertEqual(endpoint["support_status"], "out_of_domain")
            self.assertIsNone(endpoint["prediction"])
            self.assertNotIn("fallback", endpoint["support"])
            self.assertEqual(
                endpoint["support"]["reasons"], ["sequence_length_outside_training_range"]
            )
            self.assertEqual(
                endpoint["support"]["chain_length"],
                {
                    "training_min_aa": 244,
                    "training_max_aa": 480,
                    "query_by_chain_aa": {"test": 653},
                    "outside_training_range": ["test"],
                },
            )

    def test_inconsistent_exposure_ranges_do_not_use_the_conditions_fallback(self):
        row = next(
            record
            for record in self.rows
            if record["observation_id"] == "ob-173d06a9aac5b7999a6af94c"
        )
        fields = (
            "task_id",
            "domain",
            "unit",
            "construct_id",
            "denominator",
            "readout_id",
        )
        query = {key: row[key] for key in fields}
        query["exposure"] = {"ph": 10, "temperature_c": 25, "duration_h": 1}
        controls = (
            {**query, "exposure_metadata": {"temperature_min_c": 25, "temperature_max_c": 35}},
            {key: row[key] for key in (*fields, "exposure_id")},
        )
        invalid = (
            ("exposure_temperature_c", {"temperature_min_c": 35, "temperature_max_c": 40}),
            ("exposure_temperature_c", {"temperature_min_c": 40, "temperature_max_c": 35}),
            ("exposure_duration_h", {"duration_min_h": 24, "duration_max_h": 24}),
            ("exposure_duration_h", {"duration_min_h": 24}),
            ("exposure_duration_h", {"duration_max_h": 0.5}),
        )
        results = self.predict(
            [*controls, *({**query, "exposure_metadata": details} for _, details in invalid)],
            MODELS,
            VIEWS,
        )["cases"]
        for result in results[: len(controls)]:
            self.assertIsNotNone(result["endpoint"]["prediction"])
            self.assertEqual(result["endpoint"]["support_status"], "limited")
        for (field, _), result in zip(invalid, results[len(controls) :], strict=True):
            endpoint = result["endpoint"]
            self.assertEqual(endpoint["support_status"], "out_of_domain")
            self.assertEqual(endpoint["support"]["exposure"][field], "inconsistent_exposure_range")
            self.assertIn("requested_exposure_fields_inconsistent", endpoint["support"]["reasons"])
            self.assertIsNone(endpoint["prediction"])
            self.assertNotIn("fallback", endpoint["support"])

    @unittest.skipUnless(BUFFER_OVERLAY.is_file(), "The reviewed buffer sidecar is required")
    def test_reviewed_formulation_coverage_is_independent_of_residual_prediction(self):
        row = next(
            record
            for record in self.rows
            if record["observation_id"] == "ob-173d06a9aac5b7999a6af94c"
        )
        glcdh = {
            key: row[key]
            for key in (
                "task_id",
                "domain",
                "unit",
                "construct_id",
                "denominator",
                "exposure_id",
                "readout_id",
            )
        }
        # The external EstSIT01 panel has a different exposure buffer and retest.
        estsit01 = {
            **{key: glcdh[key] for key in ("task_id", "domain", "unit", "denominator")},
            "construct_id": "estsit01-vector-encoded",
            "exposure": {"ph": 9, "temperature_c": 30, "duration_h": 1},
            "exposure_metadata": {"buffer": "Tris-HCl", "buffer_molar": 0.05},
            "readout_protocol": {
                "assay_duration_h": 1 / 6,
                "assay_format": "RP-HPLC monoester formation",
                "buffer": "200 mM PBS",
                "ph": 8,
                "substrate": "meso-dimethyl ester",
                "substrate_concentration_molar": 0.01,
                "temperature_c": 30,
            },
        }
        prospective = {key: value for key, value in glcdh.items() if key != "exposure_id"}
        prospective["exposure"] = {"ph": 10, "temperature_c": 25, "duration_h": 1}
        details = {"buffer": "phosphate", "buffer_molar": 0.01}
        report = self.predict(
            [
                glcdh,
                estsit01,
                {**prospective, "exposure_metadata": details},
                {
                    **prospective,
                    "exposure_metadata": {**details, "buffer_concentration_molar": 0.05},
                },
            ],
            MODELS,
            VIEWS,
        )
        self.assertEqual(
            report["buffer_overlay_sha256"], sha256(BUFFER_OVERLAY.read_bytes()).hexdigest()
        )
        exact, external, valid, malformed = (case["endpoint"] for case in report["cases"])

        self.assertIsNotNone(exact["prediction"])
        self.assertEqual(exact["support_status"], "limited")
        self.assertEqual(exact["calibration_status"], "not_calibrated_for_external_use")
        exact_support = exact["support"]
        self.assertEqual(
            exact_support["training_at_same_temperature_and_duration"]["observed_ph"],
            [9, 9.5, 10, 10.5],
        )
        formulation = exact_support["reviewed_formulation_support"]
        self.assertEqual(formulation["query_buffer_name"], "phosphate")
        self.assertEqual(formulation["query_reported_exposure_buffer_molar"], 0.01)
        joint = formulation["also_same_readout_and_denominator"]
        self.assertEqual(joint["training_observations"], 16)
        self.assertEqual(joint["observations_at_query_ph"], 4)

        self.assertIsNone(external["prediction"])
        self.assertEqual(external["support_status"], "out_of_domain")
        self.assertIn(
            "readout_protocol_is_outside_endpoint_support", external["support"]["reasons"]
        )
        matched = external["support"]["training_at_same_temperature_and_duration"]
        self.assertEqual(matched["observed_ph"], [10, 11, 12, 13])
        self.assertEqual(matched["training_observations"], 6)
        self.assertEqual(matched["exact_readout_training_observations"], 0)
        external_formulation = external["support"]["reviewed_formulation_support"]
        self.assertEqual(external_formulation["same_buffer_name"]["training_observations"], 0)
        self.assertEqual(
            external_formulation["also_same_readout_and_denominator"]["training_observations"], 0
        )

        self.assertIsNotNone(valid["prediction"])
        self.assertEqual(malformed["prediction"], valid["prediction"])
        self.assertEqual(malformed["support_status"], "limited")
        self.assertEqual(
            malformed["support"]["reviewed_formulation_support"]["query_buffer_status"],
            "query_buffer_metadata_inconsistent_or_invalid",
        )

    def test_low_complexity_sequence_cannot_use_the_conditions_fallback(self):
        enzyme = self.case("enzyme_residual_activity_after_alkali")
        enzyme.pop("construct_id")
        enzyme["chains"] = [{"chain_id": "poly-Asp", "role": "query", "sequence": "D" * 24}]
        (report,) = self.predict([enzyme], MODELS, VIEWS)["cases"]
        endpoint = report["endpoint"]
        self.assertEqual(endpoint["support_status"], "out_of_domain")
        self.assertEqual(endpoint["support"]["reasons"], ["sequence_composition_out_of_domain"])
        self.assertIsNone(endpoint["prediction"])
        self.assertNotIn("fallback", endpoint["support"])
        self.assertEqual(
            {
                (row["chain_id"], row["start"], row["end"])
                for row in endpoint["sequence_annotations"]
            },
            {("poly-Asp", 1, 24)},
        )
        self.assertTrue(
            all(row["negative_score"] is None for row in endpoint["sequence_annotations"])
        )


@unittest.skipUnless(find_spec("numpy"), "NumPy is required for frozen endpoint inference")
class FrozenPopulation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(ROOT / "datasets/alkaliprotein"))
        try:
            from predict_integrity_endpoints import load_bundle, load_residual_buffer_overlay
        finally:
            sys.path.pop(0)
        cls.load_bundle = staticmethod(load_bundle)
        cls.load_residual_buffer_overlay = staticmethod(load_residual_buffer_overlay)

    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name)
        self.views = self.path / "views"
        self.views.mkdir()
        self.model_file = self.path / "models.json"
        self.endpoint = {
            "task_id": "enzyme_residual_activity_after_alkali",
            "domain": "enzyme",
            "unit": "percent",
        }
        self.key = tuple(self.endpoint.values())

    def write_view(self, flags):
        observations = [
            {
                **self.endpoint,
                "observation_id": oid,
                "construct_id": "sample",
                "model_eligible": "true",
                "redistribution": flag,
                "denominator": "same_construct_untreated",
                "study_id": "study",
                "exposure_id": f"exposure-{oid}",
                "exposure_ph": 10,
            }
            for oid, flag in flags.items()
        ]
        chain = {
            "sequence": "ANG",
            "sequence_sha256": sha256(b"ANG").hexdigest(),
            "chain_role": "enzyme",
            "copy_number": 1,
        }
        constructs = [{"construct_id": "sample", "chains_json": json.dumps([chain])}]
        tables = {}
        for name, rows in (("observations.csv", observations), ("constructs.csv", constructs)):
            path = self.views / name
            with path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
                writer.writeheader()
                writer.writerows(rows)
            tables[name] = {"sha256": sha256(path.read_bytes()).hexdigest(), "rows": len(rows)}
        manifest = self.views / "views_manifest.json"
        manifest.write_text(json.dumps({"tables": tables}), encoding="utf-8")
        self.views_sha = sha256(manifest.read_bytes()).hexdigest()

    def write_model(self, count, *, public=False, **model_fields):
        bundle = {
            "training_population": "redistribution_reviewed_public" if public else "local_reviewed",
            "views_manifest_sha256": self.views_sha,
            "models": [
                {
                    **self.endpoint,
                    "training_rows": count,
                    "construct_ids": ["sample"],
                    "denominators": ["same_construct_untreated"],
                    **model_fields,
                }
            ],
        }
        if public:
            bundle["public_evaluation_boundary"] = {
                "snapshot_manifest_sha256": "a" * 64,
                "published_candidates_already_in_development": count,
            }
        self.model_file.write_text(json.dumps(bundle), encoding="utf-8")

    def cohort_ids(self):
        _, index, _ = self.load_bundle(self.model_file, self.views)
        return [row["observation_id"] for row in index[self.key][1]]

    def test_legacy_local_and_public_lock_use_different_checked_populations(self):
        self.write_view({"reviewed": "reviewed", "local-only": "unresolved"})
        self.write_model(2)
        self.assertEqual(self.cohort_ids(), ["reviewed", "local-only"])
        self.write_model(1, public=True)
        self.assertEqual(self.cohort_ids(), ["reviewed"])

    def test_public_subset_uses_exact_ids_and_rejects_ambiguous_legacy_split(self):
        self.write_view({"first": "reviewed", "second": "reviewed", "local-only": "unresolved"})
        self.write_model(1, public=True)
        with self.assertRaisesRegex(ValueError, "public population cannot be identified"):
            self.cohort_ids()
        self.write_model(1, public=True, training_observation_ids=["second"])
        self.assertEqual(self.cohort_ids(), ["second"])
        for value in ("local-only", "absent"):
            self.write_model(1, public=True, training_observation_ids=[value])
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "Frozen public IDs"):
                self.cohort_ids()

    def test_pinned_cohort_cannot_hide_view_or_bundle_digest_changes(self):
        self.write_view({"reviewed": "reviewed", "local-only": "unresolved"})
        self.write_model(1, public=True, training_observation_ids=["reviewed"])
        obs = self.views / "observations.csv"
        original = obs.read_bytes()
        obs.write_bytes(original.replace(b"local-only", b"replaced"))
        with self.assertRaisesRegex(ValueError, "freeze checksum differs"):
            self.cohort_ids()
        obs.write_bytes(original)
        metrics = self.model_file.with_name("metrics.json")
        metrics.write_text(json.dumps({"frozen_models_sha256": "b" * 64}), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "model hash mismatch"):
            self.cohort_ids()

    def write_buffer_overlay(self, ids, *, corrupt=None):
        path = self.path / "native-buffer.tsv"
        fields = (
            "observation_id",
            "study_id",
            "exposure_id",
            "exposure_ph",
            "concentration_basis",
            "reviewed_buffer_name",
            "reviewed_exposure_buffer_molar",
        )
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            for oid in ids:
                writer.writerow(
                    {
                        "observation_id": oid,
                        "study_id": "wrong-study" if oid == corrupt else "study",
                        "exposure_id": f"exposure-{oid}",
                        "exposure_ph": 10,
                        "concentration_basis": "reported_incubation_buffer",
                        "reviewed_buffer_name": "phosphate",
                        "reviewed_exposure_buffer_molar": 0.05,
                    }
                )
        return path

    def test_public_buffer_overlay_verifies_full_sidecar_and_returns_only_selected_rows(self):
        self.write_view({"reviewed": "reviewed", "local-only": "unresolved"})
        self.write_model(1, public=True)
        _, index, _ = self.load_bundle(self.model_file, self.views)
        path = self.write_buffer_overlay(("reviewed", "local-only"))
        with patch("predict_integrity_endpoints.DEFAULT_BUFFER_OVERLAY", path):
            overlay, fingerprint = self.load_residual_buffer_overlay(index, self.views, path)
            self.assertEqual(set(overlay), {"reviewed"})
            self.assertEqual(fingerprint, sha256(path.read_bytes()).hexdigest())
            self.write_buffer_overlay(("reviewed", "local-only"), corrupt="local-only")
            with self.assertRaisesRegex(ValueError, "exposure mismatch for local-only"):
                self.load_residual_buffer_overlay(index, self.views, path)
            self.write_buffer_overlay(("reviewed",))
            with self.assertRaisesRegex(ValueError, "Buffer overlay cohort mismatch"):
                self.load_residual_buffer_overlay(index, self.views, path)
        overlay, _ = self.load_residual_buffer_overlay(index, self.views, path)
        self.assertEqual(set(overlay), {"reviewed"})


if __name__ == "__main__":
    unittest.main()
