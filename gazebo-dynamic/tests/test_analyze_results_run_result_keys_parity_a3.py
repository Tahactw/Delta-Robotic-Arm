"""Parity: analyze_results.py result key names vs run_result.json (#1234).

Stdlib only; AST/JSON parse, target code never imported/executed.
Committed run_result.json is the seed7 result (6/6); key sets pinned
in exact order, report-only divergences named.
"""
import ast, json, os, unittest
ROOT = os.path.join(os.path.dirname(__file__), "..")
SRC = os.path.join(ROOT, "scripts", "analyze_results.py")
RESULT = os.path.join(ROOT, "results", "run_result.json")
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

class TestAnalyzeResultsRunResultParity(unittest.TestCase):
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

    def test_colors_counts_parity(self):
        self.assertEqual(self.consts["EXPECTED_COLORS"], COLORS)
        self.assertEqual(tuple(self.result["counts"].keys()), COLORS)
        self.assertEqual(self.result["counts"],
                         {"red": 2, "green": 2, "blue": 2})
        self.assertEqual(sum(self.result["counts"].values()),
                         self.result["cubes"])

    def test_event_and_final_field_parity(self):
        self.assertEqual(self.consts["EVENT_FIELDS"], EVENT_FIELDS)
        self.assertEqual(self.consts["FINAL_FIELDS"], FINAL_FIELDS)
        self.assertEqual(len(self.result["events"]), 6)
        for event in self.result["events"]:
            self.assertEqual(tuple(event.keys()), EVENT_FIELDS)
        self.assertEqual(len(self.result["final"]), 6)
        for key, entry in self.result["final"].items():
            self.assertEqual(tuple(entry.keys()), FINAL_FIELDS)
            self.assertTrue(entry["in_correct_box"], key)
            self.assertEqual(len(entry["pos"]), 3, key)

    def test_final_key_pattern_and_seed_values(self):
        self.assertIn(r'FINAL_KEY_RE = re.compile(r"^cube_(\d+)_([a-z]+)$"',
                      self.src)
        self.assertIn(r'SEED_RE = re.compile(r"seed[_-]?(\d+)"', self.src)
        self.assertEqual(sorted(self.result["final"].keys()),
                         ["cube_0_red", "cube_1_green", "cube_2_blue",
                          "cube_3_red", "cube_4_green", "cube_5_blue"])
        self.assertEqual(self.result["seed"], 7)
        self.assertEqual(self.result["cubes"], 6)
        self.assertEqual(self.result["sorted"], 6)
        self.assertEqual(self.result["verified"], 6)
        self.assertEqual(self.result["belt"], 0.1)

    def test_report_field_divergence_pinned(self):
        fields = []
        for node in self.tree.body:
            if isinstance(node, ast.ClassDef) and node.name == "FileReport":
                fields = [n.target.id for n in node.body
                          if isinstance(n, ast.AnnAssign)
                          and isinstance(n.target, ast.Name)]
        self.assertEqual(fields, REPORT_FIELDS)
        shared = set(REPORT_FIELDS) & set(REQUIRED)
        self.assertEqual(shared, {"counts", "sorted", "cubes", "belt",
                                  "seed", "sim_time", "events", "verified"})
        # report-only names never appear as result keys; final is
        # result-only (report carries final_entries/final_in_correct_box)
        self.assertNotIn("final", REPORT_FIELDS)
        for name in ("verified_percent", "final_entries",
                     "final_in_correct_box", "filename_seed", "duplicate_of"):
            self.assertNotIn(name, self.result)
if __name__ == "__main__":
    unittest.main()
