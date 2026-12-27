"""Parity: analytic_matrix.csv header vs THROUGHPUT.md metric names (#1172).

Stdlib only; text/CSV parse. CSV is the analytic layer
(source=analytic_model_not_gazebo, 48 points); THROUGHPUT.md also
carries measured anchors -- pinned separately, never mixed.
"""
import csv, os, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
CSV = os.path.join(ROOT, "results", "analytic_matrix.csv")
DOC = os.path.join(ROOT, "THROUGHPUT.md")
HEADER = ["source","belt_speed_mm_s","cube_mass_g","arrival_gap_s",
 "speed_scale","spacing_mm","cubes","cycle_s","pick_window_s",
 "max_throughput_cubes_per_min","stream_length_m","belt_length_m",
 "suction_cap_n","payload_weight_n","suction_margin_x",
 "payload_torque_increment_nm","torque_cap_nm","feasible_analytic",
 "binding_constraints"]
# header name -> exact THROUGHPUT.md phrase carrying that metric
DOC_PHRASES = {
 "belt_speed_mm_s": "belt 100/150/200 mm/s",
 "cube_mass_g": "mass 50/200/350/500 g",
 "arrival_gap_s": "arrival gap 4.6/7.57/9.0/11.0 s",
 "cubes": "12 cubes, 3 colours",
 "cycle_s": "cycle 8.73 s",
 "max_throughput_cubes_per_min": "6.9 cubes/min",
 "feasible_analytic": "12/48",
}
DOC_ONLY = ["saturation 0.79%", "cycle 10.36 s/cube", "12/12 verified",
            "13.0 cubes/min claim are withdrawn", "MEASURED_CYCLE_S"]

class TestAnalyticMatrixThroughputParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(CSV, newline="", encoding="utf-8") as fh:
            cls.rows = list(csv.DictReader(fh)); cls.header = list(cls.rows[0])
        cls.doc = open(DOC, encoding="utf-8").read()

    def test_header_exact_19_cols_48_rows(self):
        self.assertEqual(self.header, HEADER)
        self.assertEqual(len(self.rows), 48)
        self.assertEqual({r["source"] for r in self.rows},
                         {"analytic_model_not_gazebo"})

    def test_grid_values_match_doc_anchor(self):
        self.assertEqual(sorted({float(r["belt_speed_mm_s"]) for r in self.rows}),
                         [100.0, 150.0, 200.0])
        self.assertEqual(sorted({float(r["cube_mass_g"]) for r in self.rows}),
                         [50.0, 200.0, 350.0, 500.0])
        self.assertEqual(sorted({float(r["arrival_gap_s"]) for r in self.rows}),
                         [4.6, 7.57, 9.0, 11.0])
        self.assertEqual({r["cubes"] for r in self.rows}, {"12"})
        self.assertEqual({r["cycle_s"] for r in self.rows}, {"8.73"})
        self.assertEqual({r["torque_cap_nm"] for r in self.rows}, {"1.4"})

    def test_doc_phrases_for_shared_metrics(self):
        for name, phrase in DOC_PHRASES.items():
            self.assertIn(name, HEADER)
            self.assertIn(phrase, self.doc, name)
        self.assertIn("results/analytic_matrix.csv", self.doc)

    def test_feasibility_and_throughput_ceiling(self):
        feas = [r for r in self.rows if r["feasible_analytic"] == "True"]
        self.assertEqual(len(feas), 12)
        self.assertEqual({r["arrival_gap_s"] for r in feas}, {"11.0"})
        self.assertEqual({r["binding_constraints"] for r in feas}, {"none"})
        self.assertEqual(max(float(r["max_throughput_cubes_per_min"])
                             for r in self.rows), 6.9)

    def test_doc_only_measured_names_absent_from_header(self):
        for phrase in DOC_ONLY:
            self.assertIn(phrase, self.doc)
        # measured-layer names never appear as analytic CSV columns
        for name in ("saturation", "verified", "measured", "colours"):
            self.assertFalse(any(name in h for h in HEADER), name)
        # csv-only derived columns have no doc metric phrase (pinned)
        csv_only = set(HEADER) - set(DOC_PHRASES)
        self.assertEqual(csv_only, {"source","speed_scale","spacing_mm",
            "pick_window_s","stream_length_m","belt_length_m","suction_cap_n",
            "payload_weight_n","suction_margin_x",
            "payload_torque_increment_nm","torque_cap_nm",
            "binding_constraints"})
if __name__ == "__main__":
    unittest.main()
