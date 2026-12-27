"""Parity: pid_pd_metrics.py output names vs pid_compare.csv header (#1171).

Stdlib only; AST/text parse, never imports/executes target code.
pid_pd_metrics is the analytic single-joint layer (kp8/kd0.55/ki1.2,
cap 1.40); pid_compare.csv is the bench_step layer. Names/units differ
by design -- pinned exactly, layers never mixed, no measured claim.
"""
import ast, csv, os, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "pid_pd_metrics.py")
CSV = os.path.join(ROOT, "results", "pid_compare.csv")
METRIC_KEYS = ["samples","error_rms_rad","error_mean_abs_rad",
 "error_max_abs_rad","error_final_rad","torque_rms_nm","torque_peak_nm",
 "torque_integral_abs_nm_s","saturation_percent","settling_time_s",
 "overshoot_percent"]
HEADER = ["case","overshoot_pct","settling_s","ss_error_mrad",
 "rms_error_mrad","peak_torque_nm","rms_torque_nm","saturation_pct"]
CASES = ["PD_payload0.0","PD_payload0.05","PID_payload0.0","PID_payload0.05"]
# csv column -> script metric name (renamed + unit-scaled), pinned
RENAMES = {"overshoot_pct":"overshoot_percent","settling_s":"settling_time_s",
 "rms_error_mrad":"error_rms_rad","peak_torque_nm":"torque_peak_nm",
 "rms_torque_nm":"torque_rms_nm","saturation_pct":"saturation_percent"}

def func_dict_keys(tree, name):
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name == name:
            for sub in ast.walk(node):
                if isinstance(sub, ast.Assign) and isinstance(sub.value, ast.Dict):
                    return [k.value for k in sub.value.keys]
    return []

class TestPidPdMetricsCsvParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = open(SCRIPT, encoding="utf-8").read()
        cls.tree = ast.parse(cls.src)
        with open(CSV, newline="", encoding="utf-8") as fh:
            cls.rows = list(csv.DictReader(fh)); cls.header = list(cls.rows[0])

    def test_header_and_cases_exact(self):
        self.assertEqual(self.header, HEADER)
        self.assertEqual([r["case"] for r in self.rows], CASES)

    def test_metric_keys_exact(self):
        self.assertEqual(func_dict_keys(self.tree, "metrics"), METRIC_KEYS)

    def test_renames_are_the_only_shared_concepts(self):
        for csv_name, script_name in RENAMES.items():
            self.assertIn(csv_name, HEADER); self.assertIn(script_name, METRIC_KEYS)
        # no name is spelled identically in both layers
        self.assertEqual(set(HEADER) & set(METRIC_KEYS), set())
        # csv-only: case key + steady-state error (script has final/mean/max)
        self.assertEqual(set(HEADER) - set(RENAMES), {"case", "ss_error_mrad"})
        self.assertNotIn("ss_error_mrad", self.src)

    def test_script_only_outputs_pinned(self):
        script_only = set(METRIC_KEYS) - set(RENAMES.values())
        self.assertEqual(script_only, {"samples","error_mean_abs_rad",
            "error_max_abs_rad","error_final_rad","torque_integral_abs_nm_s"})
        # script writes pid_vs_pd.json/md, never pid_compare.csv
        self.assertIn('"pid_vs_pd.json"', self.src)
        self.assertNotIn("pid_compare.csv", self.src)

    def test_gains_cap_and_saturation_anchor(self):
        self.assertIn("KP, KD, KI = 8.0, 0.55, 1.2", self.src)
        self.assertIn("TORQUE_CAP_NM = 1.40", self.src)
        for r in self.rows:
            self.assertEqual(float(r["peak_torque_nm"]), 1.4)
            self.assertEqual(r["saturation_pct"], "0.0333")
if __name__ == "__main__":
    unittest.main()
