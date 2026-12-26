"""Consistency: octave-pid-a/metrics_table.md Layer A vs graphs-A3 CSV (#262).

Stdlib only. Analytic/not-measured labelling is asserted, no Octave run,
no new numbers. Run: python3 -m unittest discover -s gazebo-dynamic/tests -v
"""
import csv
import os
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
TABLE = os.path.join(ROOT, "octave-pid-a", "metrics_table.md")
CSV_PATH = os.path.join(ROOT, "octave-pid-a", "graphs-A3", "pid_pd_metrics.csv")

# markdown row label -> (csv metric, cell index or None)
ROWS = {
    "error RMS (rad)": ("error_rms_rad", None),
    "error mean abs (rad)": ("error_mean_abs_rad", None),
    "final error (rad)": ("error_final_rad", None),
    "overshoot %": ("overshoot_percent", None),
    "integral abs tau (N*m*s)": ("torque_integral_abs_nm_s", None),
    "saturation %": ("saturation_percent", None),
}


def layer_a_rows(text):
    section = text.split("## Layer A", 1)[1].split("## Layer B", 1)[0]
    rows = {}
    for line in section.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) == 3 and cells[0] not in ("metric", "---"):
            rows[cells[0]] = cells[1:]
    return rows


def first_number(cell):
    match = re.search(r"-?\d+(?:\.\d+)?", cell)
    return match.group(0) if match else None


def rounding_tol(token):
    decimals = len(token.split(".")[1]) if "." in token else 0
    return 0.5 * 10 ** (-decimals) + 1e-12


class TestOctaveMetricsTable(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(TABLE, encoding="utf-8") as fh:
            cls.text = fh.read()
        cls.rows = layer_a_rows(cls.text)
        with open(CSV_PATH, newline="", encoding="utf-8") as fh:
            cls.csv = {r["metric"]: r for r in csv.DictReader(fh)}

    def test_analytic_labelling_present(self):
        self.assertIn("analytic", self.text.lower())
        self.assertIn("not measured", self.text.lower())
        self.assertIn("Layer A", self.text)
        self.assertIn("do not mix", self.text)

    def test_numeric_rows_agree_within_rounding(self):
        for label, (metric, _) in ROWS.items():
            self.assertIn(label, self.rows, label)
            self.assertIn(metric, self.csv, metric)
            for cell, column in zip(self.rows[label], ("pid_ki1.2", "pd_ki0")):
                token = first_number(cell)
                self.assertIsNotNone(token, (label, cell))
                self.assertAlmostEqual(
                    float(token), float(self.csv[metric][column]),
                    delta=rounding_tol(token),
                    msg=f"{label} {column}: table {token} vs csv "
                        f"{self.csv[metric][column]}")

    def test_torque_rms_peak_row(self):
        cells = self.rows["torque RMS / peak (N*m)"]
        for cell, column in zip(cells, ("pid_ki1.2", "pd_ki0")):
            rms_token, peak_token = [p.strip() for p in cell.split("/")]
            self.assertAlmostEqual(float(rms_token),
                                   float(self.csv["torque_rms_nm"][column]),
                                   delta=rounding_tol(rms_token))
            self.assertAlmostEqual(float(peak_token),
                                   float(self.csv["torque_peak_nm"][column]),
                                   delta=rounding_tol(peak_token))

    def test_settling_null_both(self):
        self.assertEqual(self.csv["settling_time_s"]["pid_ki1.2"], "None")
        self.assertEqual(self.csv["settling_time_s"]["pd_ki0"], "None")
        for cell in self.rows["settling 2% (s)"]:
            self.assertIn("null", cell)

    def test_saturation_sample_count_note(self):
        # 0.0333% of the analytic series is 1/3001 samples in both columns.
        for column in ("pid_ki1.2", "pd_ki0"):
            pct = float(self.csv["saturation_percent"][column])
            self.assertAlmostEqual(pct, 100.0 / 3001.0, delta=1e-9)
        self.assertIn("1/3001", self.rows["saturation %"][0])


if __name__ == "__main__":
    unittest.main()
