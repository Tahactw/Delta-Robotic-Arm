"""Parity: metrics_report.py field names vs pid_vs_pd.json keys (#1264).

Stdlib only; AST/JSON parse, target code never imported/executed.
pid_vs_pd.json is the ANALYTIC step layer (note says not
Gazebo-measured); metrics_report reads measured control logs. Field
sets are disjoint apart from the shared 1.40 N*m cap anchor; the two
layers must not be mixed.
"""
import ast, json, os, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SRC = os.path.join(ROOT, "scripts", "metrics_report.py")
RESULT = os.path.join(ROOT, "results", "pid_pd", "pid_vs_pd.json")
METRIC_KEYS = ("samples", "error_rms_rad", "error_mean_abs_rad",
 "error_max_abs_rad", "error_final_rad", "torque_rms_nm",
 "torque_peak_nm", "torque_integral_abs_nm_s", "saturation_percent",
 "settling_time_s", "overshoot_percent")
SERIES_FIELDS = ["count", "mean", "mean_abs", "rms", "max", "max_abs"]
TORQUE_FIELDS = ["column", "samples", "saturated_samples",
                 "saturation_percent", "peak_abs"]
REPORT_FIELDS = ["path", "seed", "rows", "duration_s", "torque_limit",
 "torque_columns", "torque_by_joint", "torque_rows",
 "torque_saturated_rows", "torque_saturation_percent",
 "torque_peak_abs", "closure_column", "closure_unit", "closure",
 "tracking", "invalid_cells", "duplicate_of", "warnings"]
AGGREGATE_KEYS = ("files", "unique_files", "rows", "torque_rows",
 "torque_saturated_rows", "torque_saturation_percent",
 "closure_count", "closure_mean", "closure_max")

def class_fields(tree, name):
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and node.name == name:
            return [s.target.id for s in node.body
                    if isinstance(s, ast.AnnAssign)
                    and isinstance(s.target, ast.Name)]
    raise AssertionError(name)

def func_return_dict_keys(tree, name):
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == name:
            for sub in ast.walk(node):
                if isinstance(sub, ast.Return) and isinstance(sub.value, ast.Dict):
                    return tuple(k.value for k in sub.value.keys)
    raise AssertionError(name)

class TestMetricsReportPidVsPdParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = open(SRC, encoding="utf-8").read()
        cls.tree = ast.parse(cls.src)
        with open(RESULT, encoding="utf-8") as fh:
            cls.result = json.load(fh)

    def test_result_top_and_metric_keys_exact(self):
        self.assertEqual(tuple(self.result.keys()), ("note", "pid", "pd"))
        for side in ("pid", "pd"):
            self.assertEqual(tuple(self.result[side].keys()), METRIC_KEYS)
            self.assertEqual(self.result[side]["samples"], 3001)
            self.assertIsNone(self.result[side]["settling_time_s"])
            self.assertEqual(self.result[side]["overshoot_percent"], 0.0)
        # Analytic layer, explicitly not measured; PID beats PD on RMS
        # and final error in this layer only.
        self.assertIn("ANALYTIC", self.result["note"])
        self.assertIn("not Gazebo-measured", self.result["note"])
        self.assertLess(self.result["pid"]["error_rms_rad"],
                        self.result["pd"]["error_rms_rad"])
        self.assertAlmostEqual(self.result["pid"]["error_final_rad"],
                               0.008, places=9)
        self.assertAlmostEqual(self.result["pd"]["error_final_rad"],
                               0.0125, places=9)

    def test_report_dataclass_fields_exact(self):
        self.assertEqual(class_fields(self.tree, "SeriesStats"),
                         SERIES_FIELDS)
        self.assertEqual(class_fields(self.tree, "TorqueStats"),
                         TORQUE_FIELDS)
        self.assertEqual(class_fields(self.tree, "FileReport"),
                         REPORT_FIELDS)
        self.assertEqual(func_return_dict_keys(self.tree, "aggregate"),
                         AGGREGATE_KEYS)

    def test_field_sets_disjoint_except_samples_and_saturation(self):
        report_names = set(SERIES_FIELDS + TORQUE_FIELDS + REPORT_FIELDS
                           + list(AGGREGATE_KEYS))
        shared = report_names & set(METRIC_KEYS)
        # Only TorqueStats.samples / saturation_percent coincide in
        # spelling; meanings differ (per-joint log vs analytic series).
        self.assertEqual(shared, {"samples", "saturation_percent"})
        # The report's headline name never appears in the analytic JSON.
        self.assertIn("torque_saturation_percent", REPORT_FIELDS)
        self.assertNotIn("torque_saturation_percent", METRIC_KEYS)
        for key in METRIC_KEYS:
            if key not in shared:
                self.assertNotIn(key, report_names)

    def test_cap_anchor_140_both_sides(self):
        self.assertIn("DEFAULT_TORQUE_LIMIT = 1.40", self.src)
        self.assertIn("cap=1.4", self.result["note"])
        for side in ("pid", "pd"):
            self.assertEqual(self.result[side]["torque_peak_nm"], 1.4)
            self.assertAlmostEqual(
                self.result[side]["saturation_percent"],
                100.0 / 3001, places=9)
        self.assertIn("kp=8.0 kd=0.55", self.result["note"])

    def test_closure_and_tracking_names_absent_from_json(self):
        # metrics_report closure/tracking vocabulary has no counterpart
        # in the analytic pid_vs_pd layer.
        for name in ("closure_mm", "closure_column", "torque_by_joint",
                     "invalid_cells", "duplicate_of"):
            self.assertIn(name, self.src)
            self.assertNotIn(name, METRIC_KEYS)
            self.assertNotIn(name, self.result)
        self.assertIn(r"^(?:tau|torque)_?(\d+)$", self.src)

if __name__ == "__main__":
    unittest.main()
