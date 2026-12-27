"""Static parity/divergence: closure_report.py fields vs run_result_seed42.json keys (#944).
Stdlib only; parses, never imports/executes target code.
Pinned divergence: the script reads a CSV column, not this JSON."""
import ast, json, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "closure_report.py"
RESULT = ROOT / "results" / "run_result_seed42.json"

def parse():
    src = SCRIPT.read_text(encoding="utf-8")
    tree = ast.parse(src)
    consts, defaults, subscripts = {}, {}, set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name) \
                and node.targets[0].id.isupper():
            try: consts[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError): pass
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) \
                and node.func.attr == "add_argument" and node.args \
                and isinstance(node.args[0], ast.Constant):
            for kw in node.keywords:
                if kw.arg == "default":
                    try: defaults[node.args[0].value] = ast.literal_eval(kw.value)
                    except (ValueError, SyntaxError): pass
        if isinstance(node, ast.Subscript) and isinstance(node.slice, ast.Constant) \
                and isinstance(node.slice.value, str):
            subscripts.add(node.slice.value)
    return src, consts, defaults, subscripts

def all_keys(obj):
    keys = set()
    if isinstance(obj, dict):
        keys |= set(obj)
        for v in obj.values(): keys |= all_keys(v)
    elif isinstance(obj, list):
        for v in obj: keys |= all_keys(v)
    return keys

class ClosureSeed42Parity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src, cls.consts, cls.defaults, cls.subscripts = parse()
        cls.data = json.loads(RESULT.read_text(encoding="utf-8"))
    def test_seed42_top_level_keys_exact(self):
        self.assertEqual(tuple(self.data.keys()),
            ("counts","sorted","cubes","belt","seed","sim_time","events","final","verified"))
        self.assertEqual((self.data["seed"], self.data["sorted"], self.data["verified"]), (42, 6, 6))
    def test_script_column_absent_from_seed42_json(self):
        self.assertEqual(self.consts["COLUMN"], "closure_mm")
        self.assertNotIn("closure_mm", all_keys(self.data))
    def test_script_reads_csv_not_run_result_json(self):
        self.assertIn("control_log_seed42.csv", self.src)
        self.assertNotIn("run_result_seed42.json", self.src)
        self.assertNotIn("run_result", self.src)
    def test_internal_stat_fields_not_json_keys(self):
        self.assertEqual(self.subscripts, {"p95","n","breaches","max","mean"})
        self.assertTrue(self.subscripts.isdisjoint(all_keys(self.data)))
    def test_threshold_defaults(self):
        self.assertEqual(self.defaults["--warn-mm"], 1.0)
        self.assertEqual(self.defaults["--fail-mm"], 3.0)
if __name__ == "__main__":
    unittest.main()
