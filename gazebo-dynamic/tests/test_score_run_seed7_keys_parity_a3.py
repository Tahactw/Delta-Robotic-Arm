"""Parity: score_run.py output names vs run_result_seed7.json keys (#1262).

Stdlib only; AST/JSON parse, target code never imported/executed.
Score output is derived from the seed7 result; shared/renamed/output-only
and result-only names pinned exactly. Seed7 is a measured gate result
(6/6); nothing here re-measures it.
"""
import ast, json, os, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SRC = os.path.join(ROOT, "scripts", "score_run.py")
RESULT = os.path.join(ROOT, "results", "run_result_seed7.json")
RESULT_KEYS = ("counts", "sorted", "cubes", "belt", "seed", "sim_time",
               "events", "final", "verified")
OUTPUT_KEYS = ("cubes", "verified", "verified_pct", "failures",
               "sim_time_s", "cycle_s_per_cube", "torque_saturation_pct",
               "closure_error_mm", "per_cube")
PER_CUBE_KEYS = ("color", "class", "final_pose")
FAILURE_CLASSES = ("wrong_box", "missed_pick", "dropped",
                   "stacked_out_of_bounds", "missing_pose")

def func_return_dict_keys(tree, name):
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == name:
            for sub in ast.walk(node):
                if isinstance(sub, ast.Return) and isinstance(sub.value, ast.Dict):
                    return tuple(k.value for k in sub.value.keys)
    raise AssertionError(name)

class TestScoreRunSeed7Parity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = open(SRC, encoding="utf-8").read()
        cls.tree = ast.parse(cls.src)
        with open(RESULT, encoding="utf-8") as fh:
            cls.result = json.load(fh)

    def test_result_keys_exact_order_and_seed7_values(self):
        self.assertEqual(tuple(self.result.keys()), RESULT_KEYS)
        self.assertEqual(self.result["seed"], 7)
        self.assertEqual((self.result["cubes"], self.result["sorted"],
                          self.result["verified"]), (6, 6, 6))
        self.assertEqual(self.result["counts"],
                         {"red": 2, "green": 2, "blue": 2})
        self.assertEqual(self.result["belt"], 0.1)

    def test_score_output_keys_exact_order(self):
        self.assertEqual(func_return_dict_keys(self.tree, "score"),
                         OUTPUT_KEYS)
        self.assertEqual(len(OUTPUT_KEYS), 9)

    def test_shared_renamed_and_one_sided_names(self):
        shared = set(OUTPUT_KEYS) & set(RESULT_KEYS)
        self.assertEqual(shared, {"cubes", "verified"})
        # sim_time is read from the result and renamed on output.
        self.assertIn('summary.get("sim_time")', self.src)
        self.assertIn('"sim_time_s": sim_time', self.src)
        self.assertNotIn("sim_time_s", RESULT_KEYS)
        self.assertEqual(set(RESULT_KEYS) - set(OUTPUT_KEYS),
                         {"counts", "sorted", "belt", "seed", "sim_time",
                          "events", "final"})
        self.assertEqual(set(OUTPUT_KEYS) - set(RESULT_KEYS),
                         {"verified_pct", "failures", "sim_time_s",
                          "cycle_s_per_cube", "torque_saturation_pct",
                          "closure_error_mm", "per_cube"})

    def test_inputs_read_and_unread_result_fields(self):
        # Only final + sim_time are read from the result summary.
        self.assertIn('summary.get("final", {})', self.src)
        for unread in ("counts", "sorted", "belt", "seed", "events",
                       "verified", "in_correct_box"):
            self.assertNotIn(f'summary.get("{unread}")', self.src)
            self.assertNotIn(f'summary["{unread}"]', self.src)
        # per_cube entries: color/class/final_pose, final pos read via entry.
        self.assertIn('entry.get("pos")', self.src)
        for key in PER_CUBE_KEYS:
            self.assertIn(f'"{key}":', self.src)
        final = self.result["final"]
        self.assertEqual(len(final), 6)
        for entry in final.values():
            self.assertEqual(tuple(entry.keys()), ("pos", "in_correct_box"))
            self.assertTrue(entry["in_correct_box"])

    def test_failure_classes_and_thresholds(self):
        for cls in FAILURE_CLASSES + ("verified",):
            self.assertIn(f'"{cls}"', self.src)
        # Saturation counts |tau| >= 1.399 against the 1.40 N*m cap;
        # closure read from control_log.csv, absent from seed7 result.
        self.assertIn(">= 1.399", self.src)
        for col in ("tau0", "tau1", "tau2", "closure_mm"):
            self.assertIn(f'"{col}"', self.src)
            self.assertNotIn(col, RESULT_KEYS)
        self.assertIn("0.10", self.src)   # belt missed_pick band
        self.assertIn("0.02", self.src)   # belt-height tolerance
        self.assertIn("2.85", self.src)   # stacked-layer ceiling factor
        self.assertIn("0.016", self.src)  # bin floor slack
        self.assertIn("0.15", self.src)   # per-layer ceiling slack

if __name__ == "__main__":
    unittest.main()
