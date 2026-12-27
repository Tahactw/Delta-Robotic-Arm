"""analytic_matrix.csv feasibility recompute parity (#814). CSV only.

Distinct from #269 labelling/schema: this recomputes the derived
columns from the input columns and checks feasibility consistency.
"""
import csv
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CSV_PATH = ROOT / "gazebo-dynamic" / "results" / "analytic_matrix.csv"
G = 9.81


class AnalyticMatrixRecompute(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with CSV_PATH.open(newline="", encoding="utf-8") as f:
            cls.rows = list(csv.DictReader(f))

    def test_rows_present_and_labelled_analytic(self):
        self.assertGreater(len(self.rows), 0)
        for r in self.rows:
            self.assertEqual(r["source"], "analytic_model_not_gazebo")

    def test_spacing_recompute(self):
        for r in self.rows:
            expected = float(r["belt_speed_mm_s"]) * float(r["arrival_gap_s"])
            self.assertAlmostEqual(float(r["spacing_mm"]), expected,
                                   delta=1.0, msg=str(r))

    def test_payload_weight_and_suction_margin_recompute(self):
        for r in self.rows:
            weight = float(r["cube_mass_g"]) / 1000.0 * G
            self.assertAlmostEqual(float(r["payload_weight_n"]), weight,
                                   delta=0.01, msg=str(r))
            margin = float(r["suction_cap_n"]) / weight
            self.assertAlmostEqual(float(r["suction_margin_x"]), margin,
                                   delta=0.02, msg=str(r))

    def test_feasibility_consistent_with_binding_constraints(self):
        for r in self.rows:
            feasible = r["feasible_analytic"] == "True"
            self.assertEqual(feasible, r["binding_constraints"] == "none",
                             str(r))
            if not feasible:
                self.assertEqual(r["binding_constraints"],
                                 "arrival_gap_below_cycle")
        # Observed feasible operating point: only the 11.0 s gap rows.
        # (9.0 s > cycle_s 8.73 is still infeasible in the source model,
        # so feasibility is pinned to binding_constraints, not cycle_s.)
        feasible_gaps = {float(r["arrival_gap_s"]) for r in self.rows
                         if r["feasible_analytic"] == "True"}
        self.assertEqual(feasible_gaps, {11.0})


if __name__ == "__main__":
    unittest.main()
