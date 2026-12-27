"""Parity: pid_compare.py output names vs results/pid_compare.json (#1128).

Stdlib only; parses AST/text, never imports or executes pid_compare.py.
Bench layer is analytic (no Gazebo); gazebo layer in the committed JSON
is empty and pinned as such -- no measured claim.
"""
import ast
import json
import os
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "pid_compare.py")
RESULT = os.path.join(ROOT, "results", "pid_compare.json")

TOP_KEYS = ["gains", "bench_step", "ki_sweep_payload", "gazebo"]
GAIN_KEYS = ["kp", "kd", "ki_pid", "ki_pd", "cap_nm"]
BENCH_KEYS = ["ki", "payload_kg", "overshoot_pct", "settling_s",
              "ss_error_mrad", "rms_error_mrad", "peak_torque_nm",
              "rms_torque_nm", "saturation_pct"]
CASES = ["PD_payload0.0", "PD_payload0.05",
         "PID_payload0.0", "PID_payload0.05"]
GAZEBO_STAT_KEYS = ["samples", "track_err_mean_mrad",
                    "track_err_max_mrad", "torque_peak_nm",
                    "torque_rms_nm", "saturation_pct",
                    "closure_mean_mm", "closure_max_mm"]


def dict_literal_keys(tree, func_name):
    """Keys of every dict literal returned/assigned inside a function."""
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name == func_name:
            for sub in ast.walk(node):
                if isinstance(sub, ast.Dict) and sub.keys and \
                        all(isinstance(k, ast.Constant) for k in sub.keys):
                    found.append([k.value for k in sub.keys])
    return found


class TestPidCompareOutputParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(SCRIPT, encoding="utf-8") as fh:
            cls.src = fh.read()
        cls.tree = ast.parse(cls.src)
        with open(RESULT, encoding="utf-8") as fh:
            cls.data = json.load(fh)

    def test_top_and_gain_keys_exact(self):
        self.assertEqual(list(self.data), TOP_KEYS)
        self.assertEqual(list(self.data["gains"]), GAIN_KEYS)
        self.assertIn('"bench_step": bench, "ki_sweep_payload": sweep,',
                      self.src)
        self.assertIn('"gazebo": gazebo', self.src)
        gains = self.data["gains"]
        self.assertEqual((gains["kp"], gains["kd"], gains["ki_pid"],
                          gains["ki_pd"], gains["cap_nm"]),
                         (8.0, 0.55, 1.2, 0.0, 1.4))

    def test_bench_cases_and_metric_keys(self):
        self.assertEqual(list(self.data["bench_step"]), CASES)
        for case, metrics in self.data["bench_step"].items():
            self.assertEqual(list(metrics), BENCH_KEYS, case)
        self.assertIn(BENCH_KEYS, dict_literal_keys(self.tree, "run_step"))
        # Case naming is generated, not literal, in the script.
        self.assertIn('key = f"{name}_payload{payload}"', self.src)
        self.assertEqual(self.data["bench_step"]["PD_payload0.05"]["ki"], 0.0)
        self.assertEqual(
            self.data["bench_step"]["PID_payload0.05"]["ki"], 1.2)
        self.assertEqual(
            self.data["bench_step"]["PID_payload0.05"]["payload_kg"], 0.05)

    def test_ki_sweep_keys_and_values(self):
        sweep = self.data["ki_sweep_payload"]
        self.assertEqual([row["ki"] for row in sweep],
                         [0.0, 0.3, 0.6, 1.2, 2.4, 4.8])
        for row in sweep:
            self.assertEqual(list(row), BENCH_KEYS)
            self.assertEqual(row["payload_kg"], 0.05)
        self.assertIn("for ki in (0.0, 0.3, 0.6, 1.2, 2.4, 4.8)", self.src)

    def test_gazebo_layer_empty_in_json_but_defined_in_script(self):
        # Divergence pinned: script can emit gazebo stats, committed
        # JSON has none (no --log run recorded there).
        self.assertEqual(self.data["gazebo"], {})
        self.assertIn(GAZEBO_STAT_KEYS,
                      dict_literal_keys(self.tree, "parse_gazebo_log"))
        self.assertIn('return {"all": stats(lambda x: True),', self.src)
        # Only saturation_pct is shared with the bench metric names.
        self.assertEqual(set(GAZEBO_STAT_KEYS) & set(BENCH_KEYS),
                         {"saturation_pct"})

    def test_csv_header_names_subset_of_bench_keys(self):
        header = ["case", "overshoot_pct", "settling_s", "ss_error_mrad",
                  "rms_error_mrad", "peak_torque_nm", "rms_torque_nm",
                  "saturation_pct"]
        literals = [[elt.value for elt in node.elts]
                    for node in ast.walk(self.tree)
                    if isinstance(node, ast.List) and node.elts and
                    all(isinstance(e, ast.Constant) for e in node.elts)]
        self.assertIn(header, literals)
        # CSV drops ki/payload_kg (encoded in case name instead).
        self.assertEqual(set(BENCH_KEYS) - set(header),
                         {"ki", "payload_kg"})


if __name__ == "__main__":
    unittest.main()
