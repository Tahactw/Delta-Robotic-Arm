"""Cross-format consistency: pid_compare.csv vs .json + pid_vs_pd.json (#240).

Distinct from #164 (regeneration): this checks the committed artifacts
agree with each other. Two analytic layers, never mixed:
- results/pid_compare.{csv,json}: analytic step bench (payload 0/50 g).
  CSV values are printed to 4 decimal places, so CSV vs JSON tolerance
  is half a unit in the last printed place (5e-5).
- results/pid_pd/pid_vs_pd.json: analytic step 0.2 rad with 0.1 N*m
  disturbance, labelled "not Gazebo-measured" in its own note; here
  PID error RMS < PD error RMS as documented. The bench layer above
  is a different plant/scenario and makes no such ordering claim.
No measured/Gazebo numbers are asserted; PD seed 42 remains not claimed.

Run: python3 -m unittest discover -s gazebo-dynamic/tests -v
"""
import csv
import json
import os
import unittest

RESULTS = os.path.join(os.path.dirname(__file__), "..", "results")
METRICS = ("overshoot_pct", "settling_s", "ss_error_mrad",
           "rms_error_mrad", "peak_torque_nm", "rms_torque_nm",
           "saturation_pct")
CSV_TOL = 5e-5  # CSV printed to 4 decimal places


class TestPidCompareConsistency(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(os.path.join(RESULTS, "pid_compare.json")) as f:
            cls.bench = json.load(f)
        with open(os.path.join(RESULTS, "pid_compare.csv"),
                  newline="") as f:
            cls.rows = {r["case"]: r for r in csv.DictReader(f)}
        with open(os.path.join(RESULTS, "pid_pd", "pid_vs_pd.json")) as f:
            cls.analytic = json.load(f)

    def test_gains_documented(self):
        self.assertEqual(self.bench["gains"],
                         {"kp": 8.0, "kd": 0.55, "ki_pid": 1.2,
                          "ki_pd": 0.0, "cap_nm": 1.4})

    def test_csv_cases_match_json_bench(self):
        self.assertEqual(set(self.rows), set(self.bench["bench_step"]))

    def test_csv_values_match_json_within_printed_tolerance(self):
        for case, row in self.rows.items():
            want = self.bench["bench_step"][case]
            for m in METRICS:
                self.assertAlmostEqual(float(row[m]), want[m],
                                       delta=CSV_TOL,
                                       msg=f"{case} {m}")

    def test_bench_ki_and_cap(self):
        for case, entry in self.bench["bench_step"].items():
            self.assertEqual(entry["ki"],
                             1.2 if case.startswith("PID") else 0.0, case)
            self.assertLessEqual(entry["peak_torque_nm"], 1.4, case)

    def test_analytic_layer_labelled_and_pid_rms_below_pd(self):
        self.assertIn("ANALYTIC", self.analytic["note"])
        self.assertIn("not Gazebo-measured", self.analytic["note"])
        self.assertLess(self.analytic["pid"]["error_rms_rad"],
                        self.analytic["pd"]["error_rms_rad"])
        for ctrl in ("pid", "pd"):
            self.assertLessEqual(
                self.analytic[ctrl]["torque_peak_nm"], 1.4, ctrl)


if __name__ == "__main__":
    unittest.main()
