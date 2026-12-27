"""Parity: analyze_results.py result keys vs run_result_seed42.json (#1263).

Stdlib only; AST/JSON parse, target code never imported/executed.
Committed seed42 result is a measured gate result (6/6); key sets pinned
in exact order, report-only divergences named.
"""
import ast, json, os, re, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SRC = os.path.join(ROOT, "scripts", "analyze_results.py")
RESULT = os.path.join(ROOT, "results", "run_result_seed42.json")
REQUIRED = ("counts", "sorted", "cubes", "belt", "seed", "sim_time",
            "events", "final", "verified")
COLORS = ("red", "green", "blue")
EVENT_FIELDS = ("cube", "color", "detect_x", "y", "vel", "t")
FINAL_FIELDS = ("pos", "in_correct_box")
REPORT_FIELDS = ["path", "seed", "filename_seed", "cubes", "sorted",
 "verified", "verified_percent", "counts", "events", "final_entries",
 "final_in_correct_box", "belt", "sim_time", "duplicate_of",
 "errors", "warnings"]

def module_tuples(tree):
    out = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name):
            try:
                out[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                pass
    return out

def class_fields(tree, name):
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and node.name == name:
            return [s.target.id for s in node.body
                    if isinstance(s, ast.AnnAssign)
                    and isinstance(s.target, ast.Name)]
    raise AssertionError(name)

class TestAnalyzeResultsSeed42Parity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src = open(SRC, encoding="utf-8").read()
        cls.tree = ast.parse(cls.src)
        cls.consts = module_tuples(cls.tree)
        with open(RESULT, encoding="utf-8") as fh:
            cls.result = json.load(fh)

    def test_required_fields_exact_order_equals_result_keys(self):
        self.assertEqual(self.consts["REQUIRED_FIELDS"], REQUIRED)
        self.assertEqual(tuple(self.result.keys()), REQUIRED)
        self.assertEqual(len(REQUIRED), 9)
        self.assertEqual(self.result["seed"], 42)

    def test_colors_counts_parity(self):
        self.assertEqual(self.consts["EXPECTED_COLORS"], COLORS)
        self.assertEqual(tuple(self.result["counts"].keys()), COLORS)
        self.assertEqual(self.result["counts"],
                         {"red": 2, "green": 2, "blue": 2})
        self.assertEqual(sum(self.result["counts"].values()),
                         self.result["cubes"])
        self.assertEqual((self.result["cubes"], self.result["sorted"],
                          self.result["verified"]), (6, 6, 6))
        self.assertEqual(self.result["belt"], 0.1)

    def test_event_and_final_field_parity(self):
        self.assertEqual(self.consts["EVENT_FIELDS"], EVENT_FIELDS)
        self.assertEqual(self.consts["FINAL_FIELDS"], FINAL_FIELDS)
        self.assertEqual(len(self.result["events"]), 6)
        for i, event in enumerate(self.result["events"]):
            self.assertEqual(tuple(event.keys()), EVENT_FIELDS)
            self.assertEqual(event["cube"], i)
            self.assertEqual(event["color"], COLORS[i % 3])
        final = self.result["final"]
        self.assertEqual(len(final), 6)
        for key, entry in final.items():
            self.assertRegex(key, r"^cube_\d+_[a-z]+$")
            self.assertEqual(tuple(entry.keys()), FINAL_FIELDS)
            self.assertTrue(entry["in_correct_box"])
            self.assertEqual(len(entry["pos"]), 3)

    def test_filename_seed_and_final_key_patterns(self):
        self.assertIn(r'seed[_-]?(\d+)', self.src)
        self.assertIn(r"^cube_(\d+)_([a-z]+)$", self.src)
        m = re.search(r"seed[_-]?(\d+)", os.path.basename(RESULT),
                      re.IGNORECASE)
        self.assertEqual(int(m.group(1)), self.result["seed"])
        for i, key in enumerate(self.result["final"]):
            self.assertEqual(key, f"cube_{i}_{COLORS[i % 3]}")

    def test_report_field_divergence(self):
        self.assertEqual(class_fields(self.tree, "FileReport"),
                         REPORT_FIELDS)
        shared = set(REPORT_FIELDS) & set(REQUIRED)
        self.assertEqual(shared, {"seed", "cubes", "sorted", "verified",
                                  "counts", "events", "belt", "sim_time"})
        # Result-only: final (report counts it as final_entries).
        self.assertEqual(set(REQUIRED) - set(REPORT_FIELDS), {"final"})
        self.assertIn("final_entries", REPORT_FIELDS)
        self.assertIn("final_in_correct_box", REPORT_FIELDS)
        self.assertIn("verified_percent", REPORT_FIELDS)
        self.assertNotIn("verified_percent", REQUIRED)

if __name__ == "__main__":
    unittest.main()
