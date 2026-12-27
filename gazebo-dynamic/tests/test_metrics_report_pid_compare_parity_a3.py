"""Cross-file parity: metrics_report.py fields vs pid_compare.json keys (#910).

Static only (AST + JSON parse); report code is not imported or executed.
These are different layers (control-log report vs analytic bench), so
this pins the exact current key-set divergence, not runtime behaviour.
"""
import ast
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PY = ROOT / "gazebo-dynamic" / "scripts" / "metrics_report.py"
JSON_PATH = ROOT / "gazebo-dynamic" / "results" / "pid_compare.json"

BENCH_KEYS = {"ki", "payload_kg", "overshoot_pct", "settling_s",
              "ss_error_mrad", "rms_error_mrad", "peak_torque_nm",
              "rms_torque_nm", "saturation_pct"}


def py_surface():
    tree = ast.parse(PY.read_text(encoding="utf-8"))
    classes, consts, dicts = {}, {}, {}
    for node in tree.body:
        if isinstance(node, ast.ClassDef):
            classes[node.name] = [s.target.id for s in node.body
                                  if isinstance(s, ast.AnnAssign)
                                  and isinstance(s.target, ast.Name)]
        if isinstance(node, ast.Assign) and isinstance(
                node.targets[0], ast.Name):
            try:
                consts[node.targets[0].id] = ast.literal_eval(node.value)
            except Exception:
                pass
        if isinstance(node, ast.FunctionDef) and node.name in (
                "aggregate", "main"):
            for sub in ast.walk(node):
                if isinstance(sub, ast.Dict):
                    keys = [k.value for k in sub.keys
                            if isinstance(k, ast.Constant)]
                    if keys:
                        dicts.setdefault(node.name, []).append(set(keys))
    return classes, consts, dicts


class TestMetricsReportPidCompareParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.classes, cls.consts, cls.dicts = py_surface()
        cls.data = json.loads(JSON_PATH.read_text(encoding="utf-8"))

    def test_json_key_sets_pinned(self):
        self.assertEqual(set(self.data),
                         {"gains", "bench_step", "ki_sweep_payload",
                          "gazebo"})
        self.assertEqual(self.data["gazebo"], {})
        self.assertEqual(set(self.data["gains"]),
                         {"kp", "kd", "ki_pid", "ki_pd", "cap_nm"})
        for entry in self.data["bench_step"].values():
            self.assertEqual(set(entry), BENCH_KEYS)
        for entry in self.data["ki_sweep_payload"]:
            self.assertEqual(set(entry), BENCH_KEYS)

    def test_report_field_sets_pinned(self):
        self.assertEqual(self.classes["SeriesStats"],
                         ["count", "mean", "mean_abs", "rms", "max",
                          "max_abs"])
        self.assertEqual(self.classes["TorqueStats"],
                         ["column", "samples", "saturated_samples",
                          "saturation_percent", "peak_abs"])
        self.assertEqual(self.classes["FileReport"],
                         ["path", "seed", "rows", "duration_s",
                          "torque_limit", "torque_columns",
                          "torque_by_joint", "torque_rows",
                          "torque_saturated_rows",
                          "torque_saturation_percent", "torque_peak_abs",
                          "closure_column", "closure_unit", "closure",
                          "tracking", "invalid_cells", "duplicate_of",
                          "warnings"])
        self.assertIn({"files", "unique_files", "rows", "torque_rows",
                       "torque_saturated_rows",
                       "torque_saturation_percent", "closure_count",
                       "closure_mean", "closure_max"},
                      self.dicts["aggregate"])
        self.assertIn({"torque_limit", "files", "overall_unique_files"},
                      self.dicts["main"])

    def test_key_set_divergence_is_exact(self):
        report_keys = set()
        for fields in self.classes.values():
            report_keys.update(fields)
        for sets in self.dicts.values():
            for s in sets:
                report_keys.update(s)
        bench_keys = set(self.data["gains"]) | BENCH_KEYS
        # No shared field names at all today: e.g. report
        # torque_saturation_percent / torque_peak_abs vs bench
        # saturation_pct / peak_torque_nm are distinct spellings.
        self.assertEqual(report_keys & bench_keys, set())
        self.assertIn("torque_saturation_percent", report_keys)
        self.assertIn("saturation_pct", bench_keys)

    def test_torque_limit_agrees_with_bench_cap(self):
        self.assertEqual(self.consts["DEFAULT_TORQUE_LIMIT"], 1.40)
        self.assertEqual(self.data["gains"]["cap_nm"],
                         self.consts["DEFAULT_TORQUE_LIMIT"])
        self.assertEqual(self.data["gains"]["kp"], 8.0)
        self.assertEqual(self.data["gains"]["kd"], 0.55)
        self.assertEqual(self.data["gains"]["ki_pid"], 1.2)
        self.assertEqual(self.data["gains"]["ki_pd"], 0.0)


if __name__ == "__main__":
    unittest.main()
