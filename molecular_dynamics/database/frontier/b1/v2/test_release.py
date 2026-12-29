"""Check the exact scientific claim and the restricted downstream interface."""

import unittest

import numpy as np
from release import ARCHIVE, diagnostic, read, rows, run, site_summary


class TestDelivery(unittest.TestCase):
    def test_downstream(self):
        data = read(ARCHIVE / "states.json")
        self.assertEqual(data["projection"]["sha256"], run.digest(ARCHIVE / "continuous.npz"))
        with np.load(ARCHIVE / "continuous.npz") as z:
            self.assertEqual(len(z.files), 45)
            self.assertEqual(len(data["cases"]), 46)
            self.assertIsNone(data["cases"][-1]["model"])
            for obj in data["cases"]:
                self.assertFalse(any(obj[k] for k in run.DECLINE))
                if obj["case"] == "villin":
                    self.assertEqual(obj["decision"], "insufficient_data")
                    continue
                self.assertEqual(obj["decision"], "continuous_only")
                self.assertEqual(obj["projection_key"], obj["case"])
                self.assertEqual(z[obj["case"]].shape, (3, 400))
                self.assertEqual(len(obj["model"]["weight"]), len(obj["feature_order"]))

    def test_sanity(self):
        summary = rows(ARCHIVE / "summary.csv")
        site = rows(ARCHIVE / "local.csv")
        self.assertEqual([s["case"] for s in summary if s["primary"] == "True"], ["1kwgA03_320K"])
        self.assertFalse(any(s["primary_and_sensitivity"] == "True" for s in summary + site))
        self.assertEqual((len(site), sum(r["primary"] == "True" for r in site)), (36, 7))
        self.assertEqual(sum(int(r["passed_splits"]) for r in summary), 1)
        self.assertEqual(max(int(r["passed_splits"]) for r in site), 6)

    def test_short_confirmations(self):
        cfg = read(run.CONFIG)
        with np.load(ARCHIVE / "continuous.npz") as z:
            q = z["1kwgA03_320K"]
        item = diagnostic(q, cfg)[0]
        self.assertEqual(
            [item[k] for k in ("one_0", "three_0", "one_1", "three_1")], [12, 45, 8, 25]
        )
        self.assertFalse(item["stable_confirmation"])
        for bad in [q[:2], q[:, :399], np.full_like(q, np.nan)]:
            with self.assertRaises(ValueError):
                diagnostic(bad, cfg)

    def test_angle_wrap(self):
        angles = np.radians([[-179, 179, 90]])
        x = np.stack((np.sin(angles), np.cos(angles)), axis=-1)
        out = site_summary({"k": x}, "k", np.array([[0, 0, -1]]))
        self.assertAlmostEqual(abs(out["mean_deg_0"]), 180)
        self.assertIsNone(out["mean_deg_1"])
        self.assertEqual(out["n_1"], 0)

    def test_intervals(self):
        events = rows(ARCHIVE / "events.csv")
        life = rows(ARCHIVE / "lifetimes.csv")
        self.assertEqual((len(events), len(life)), (1119, 90))
        for v in life:
            part = [r for r in events if r["case"] == v["case"] and r["state"] == v["state"]]
            self.assertEqual(len(part), int(v["n_events"]))
            for tag in ("left", "right"):
                self.assertEqual(
                    sum(r[tag + "_censored"] == "True" for r in part), int(v["n_" + tag])
                )
            if v["ratio_low"]:
                self.assertLessEqual(float(v["ratio_low"]), float(v["ratio_high"]))


if __name__ == "__main__":
    unittest.main()
