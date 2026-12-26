"""Consistency: results/pid_pd json/md/SVG analytic artifacts (#263).

Stdlib only, synthetic parsing, no measured claim.
Run: python3 -m unittest discover -s gazebo-dynamic/tests -v
"""
import json
import os
import re
import unittest
import xml.etree.ElementTree as ET

DIR = os.path.join(os.path.dirname(__file__), "..", "results", "pid_pd")

ROWS = {
    "error RMS (rad)": "error_rms_rad",
    "error mean |e| (rad)": "error_mean_abs_rad",
    "error max |e| (rad)": "error_max_abs_rad",
    "final error (rad)": "error_final_rad",
    "overshoot (%)": "overshoot_percent",
    "torque RMS (N*m)": "torque_rms_nm",
    "torque peak (N*m)": "torque_peak_nm",
    "integral |tau| (N*m*s)": "torque_integral_abs_nm_s",
    "saturation (% samples)": "saturation_percent",
}


def rounding_tol(token):
    decimals = len(token.split(".")[1]) if "." in token else 0
    return 0.5 * 10 ** (-decimals) + 1e-12


class TestPidPdArtifacts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(os.path.join(DIR, "pid_vs_pd.json"), encoding="utf-8") as fh:
            cls.data = json.load(fh)
        with open(os.path.join(DIR, "pid_vs_pd.md"), encoding="utf-8") as fh:
            cls.md = fh.read()
        cls.rows = {}
        for line in cls.md.splitlines():
            # Labels may contain "|" (e.g. integral |tau|), so match the
            # known label first, then take the two value cells after it.
            for label in list(ROWS) + ["settling time 2% (s)"]:
                if label in line:
                    rest = line.split(label, 1)[1]
                    cells = [c.strip() for c in rest.strip().strip("|").split("|")]
                    cells = [c for c in cells if c]
                    if len(cells) == 2:
                        cls.rows[label] = cells

    def test_analytic_label_present(self):
        self.assertIn("ANALYTIC", self.md)
        self.assertIn("not Gazebo-measured", self.md)
        self.assertIn("not Gazebo-measured", self.data["note"])

    def test_json_vs_markdown_agree_within_rounding(self):
        for label, key in ROWS.items():
            self.assertIn(label, self.rows, label)
            for cell, case in zip(self.rows[label], ("pid", "pd")):
                self.assertAlmostEqual(
                    float(cell), float(self.data[case][key]),
                    delta=rounding_tol(cell),
                    msg=f"{label} {case}: md {cell} vs json {self.data[case][key]}")

    def test_settling_null_and_samples(self):
        self.assertIsNone(self.data["pid"]["settling_time_s"])
        self.assertIsNone(self.data["pd"]["settling_time_s"])
        self.assertEqual(self.rows["settling time 2% (s)"], ["n/a", "n/a"])
        self.assertEqual(self.data["pid"]["samples"], 3001)
        self.assertEqual(self.data["pd"]["samples"], 3001)

    def test_svgs_well_formed_with_paths(self):
        for name in ("response.svg", "error.svg", "torque.svg"):
            path = os.path.join(DIR, name)
            root = ET.parse(path).getroot()
            self.assertTrue(root.tag.endswith("svg"), name)
            polylines = [e for e in root.iter() if e.tag.endswith("polyline")]
            self.assertTrue(polylines, name)
            point_counts = [len(p.get("points", "").split()) for p in polylines]
            self.assertTrue(all(n > 100 for n in point_counts),
                            (name, point_counts))
            with open(path, encoding="utf-8") as fh:
                self.assertIn("analytic", fh.read().lower(), name)


if __name__ == "__main__":
    unittest.main()
