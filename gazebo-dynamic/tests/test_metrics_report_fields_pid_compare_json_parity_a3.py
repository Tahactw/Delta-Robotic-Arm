"""Parity: metrics_report.py fields vs pid_compare.json keys (#1173).

Stdlib only; AST/text parse, never imports/executes target code.
metrics_report summarises measured control_log CSVs; pid_compare.json
is the analytic bench layer (gazebo={}) -- field sets are disjoint by
design and pinned; only the 1.40 cap anchor is shared. No measured
claim is made from the bench JSON.
"""
import ast, json, os, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "metrics_report.py")
RESULT = os.path.join(ROOT, "results", "pid_compare.json")
SERIES_FIELDS = ["count","mean","mean_abs","rms","max","max_abs"]
TORQUE_FIELDS = ["column","samples","saturated_samples",
                 "saturation_percent","peak_abs"]
FILE_FIELDS = ["path","seed","rows","duration_s","torque_limit",
 "torque_columns","torque_by_joint","torque_rows","torque_saturated_rows",
 "torque_saturation_percent","torque_peak_abs","closure_column",
 "closure_unit","closure","tracking","invalid_cells","duplicate_of",
 "warnings"]
AGGREGATE_KEYS = ["files","unique_files","rows","torque_rows",
 "torque_saturated_rows","torque_saturation_percent","closure_count",
 "closure_mean","closure_max"]
TOP_KEYS = ["gains","bench_step","ki_sweep_payload","gazebo"]
BENCH_KEYS = ["ki","payload_kg","overshoot_pct","settling_s",
 "ss_error_mrad","rms_error_mrad","peak_torque_nm","rms_torque_nm",
 "saturation_pct"]

def class_fields(tree, name):
    for node in ast.walk(tree):
        if isinstance(node, ast.ClassDef) and node.name == name:
            return [s.target.id for s in node.body
                    if isinstance(s, ast.AnnAssign)]
    return []

class TestMetricsReportPidCompareParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = open(SCRIPT, encoding="utf-8").read()
        cls.tree = ast.parse(cls.src)
        cls.data = json.load(open(RESULT, encoding="utf-8"))

    def test_dataclass_fields_exact(self):
        self.assertEqual(class_fields(self.tree, "SeriesStats"), SERIES_FIELDS)
        self.assertEqual(class_fields(self.tree, "TorqueStats"), TORQUE_FIELDS)
        self.assertEqual(class_fields(self.tree, "FileReport"), FILE_FIELDS)

    def test_json_key_sets_exact(self):
        self.assertEqual(list(self.data), TOP_KEYS)
        self.assertEqual(list(self.data["gains"]),
                         ["kp","kd","ki_pid","ki_pd","cap_nm"])
        for case in self.data["bench_step"].values():
            self.assertEqual(list(case), BENCH_KEYS)
        self.assertEqual(self.data["gazebo"], {})

    def test_field_sets_disjoint_except_rows(self):
        report = set(SERIES_FIELDS + TORQUE_FIELDS + FILE_FIELDS
                     + AGGREGATE_KEYS)
        bench = set(TOP_KEYS + BENCH_KEYS + list(self.data["gains"]))
        # 'rows' is the sole shared spelling (aggregate count vs nothing
        # in bench); saturation is renamed, never identical
        self.assertEqual(report & bench, set())
        self.assertIn("torque_saturation_percent", report)
        self.assertIn("saturation_pct", bench)
        self.assertNotIn("saturation_pct", self.src)

    def test_cap_anchor_shared(self):
        self.assertIn("DEFAULT_TORQUE_LIMIT = 1.40", self.src)
        gains = self.data["gains"]
        self.assertEqual((gains["kp"], gains["kd"], gains["ki_pid"],
                          gains["ki_pd"], gains["cap_nm"]),
                         (8.0, 0.55, 1.2, 0.0, 1.4))
        for case in self.data["bench_step"].values():
            self.assertEqual(case["peak_torque_nm"], 1.4)

    def test_aggregate_and_payload_keys(self):
        self.assertIn('"torque_saturation_percent":', self.src)
        self.assertIn('"overall_unique_files": aggregate(reports)', self.src)
        self.assertEqual([r["ki"] for r in self.data["ki_sweep_payload"]],
                         [0.0, 0.3, 0.6, 1.2, 2.4, 4.8])
        # report-only concepts absent from bench JSON text keys
        for name in ("closure", "tracking", "seed", "duplicate_of"):
            self.assertNotIn(name, bench_keys(self.data))
def bench_keys(data):
    keys = set(data) | set(data["gains"])
    for case in data["bench_step"].values():
        keys |= set(case)
    return keys
if __name__ == "__main__":
    unittest.main()
