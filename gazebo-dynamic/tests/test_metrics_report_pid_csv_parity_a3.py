"""Parity: metrics_report.py fields vs pid_pd_metrics.csv header (#1055).

Stdlib only; parses source as AST/text, never imports/executes it.
Analytic PID/PD layer vs measured-log report fields: divergence pinned,
layers not mixed. No Octave run.
"""
import ast
import csv
import os
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
SCRIPT = os.path.join(ROOT, "gazebo-dynamic", "scripts", "metrics_report.py")
CSV_PATH = os.path.join(ROOT, "octave-pid-a", "graphs-A3", "pid_pd_metrics.csv")


def constants_and_dict_keys(path):
    tree = ast.parse(open(path, encoding="utf-8").read())
    const, dict_keys = {}, set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            try:
                const[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                pass
        if isinstance(node, ast.Dict):
            for key in node.keys:
                if isinstance(key, ast.Constant) and isinstance(key.value, str):
                    dict_keys.add(key.value)
    return const, dict_keys


class TestMetricsReportPidCsvParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.const, cls.dict_keys = constants_and_dict_keys(SCRIPT)
        with open(CSV_PATH, newline="", encoding="utf-8") as fh:
            cls.rows = list(csv.DictReader(fh))
            cls.header = list(cls.rows[0].keys()) if cls.rows else []
        cls.by_metric = {r["metric"]: r for r in cls.rows}

    def test_csv_header_exact(self):
        self.assertEqual(self.header, ["metric", "pid_ki1.2", "pd_ki0"])

    def test_metric_rows_exact(self):
        self.assertEqual(
            [r["metric"] for r in self.rows],
            ["error_rms_rad", "error_mean_abs_rad", "error_max_abs_rad",
             "error_final_rad", "torque_rms_nm", "torque_peak_nm",
             "torque_integral_abs_nm_s", "saturation_percent",
             "settling_time_s", "overshoot_percent"])

    def test_field_name_divergence_disjoint(self):
        # metrics_report aggregate/output field names share none with the
        # analytic CSV header or metric row names.
        report_fields = {"files", "unique_files", "rows", "torque_rows",
                         "torque_saturated_rows", "torque_saturation_percent",
                         "closure_count", "closure_mean", "closure_max",
                         "torque_limit", "overall_unique_files"}
        self.assertTrue(report_fields <= self.dict_keys)
        self.assertFalse(report_fields & set(self.header))
        self.assertFalse(report_fields & set(self.by_metric))
        # saturation naming diverges: percent vs saturation_percent row.
        self.assertIn("torque_saturation_percent", report_fields)
        self.assertIn("saturation_percent", self.by_metric)

    def test_torque_cap_anchor_140(self):
        self.assertEqual(self.const["DEFAULT_TORQUE_LIMIT"], 1.40)
        for column in ("pid_ki1.2", "pd_ki0"):
            self.assertEqual(float(self.by_metric["torque_peak_nm"][column]),
                             self.const["DEFAULT_TORQUE_LIMIT"])

    def test_analytic_values_labelled_by_gain_columns(self):
        # Columns encode gains (PID ki=1.2 vs PD ki=0); PID RMS < PD RMS
        # in this analytic layer only, settling null both.
        self.assertLess(float(self.by_metric["error_rms_rad"]["pid_ki1.2"]),
                        float(self.by_metric["error_rms_rad"]["pd_ki0"]))
        self.assertEqual(self.by_metric["settling_time_s"]["pid_ki1.2"], "None")
        self.assertEqual(self.by_metric["settling_time_s"]["pd_ki0"], "None")


if __name__ == "__main__":
    unittest.main()
