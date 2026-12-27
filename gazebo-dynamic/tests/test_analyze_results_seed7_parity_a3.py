"""Static parity: analyze_results.py fields vs run_result_seed7.json keys (#942).
Stdlib only; parses, never imports/executes target code."""
import ast, json, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "analyze_results.py"
RESULT = ROOT / "results" / "run_result_seed7.json"

def constants():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    out = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name) \
                and node.targets[0].id.isupper():
            try: out[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError): pass
    return out

class AnalyzeSeed7Parity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = constants()
        cls.data = json.loads(RESULT.read_text(encoding="utf-8"))
    def test_required_fields_exactly_top_level_keys_in_order(self):
        self.assertEqual(self.consts["REQUIRED_FIELDS"], tuple(self.data.keys()))
    def test_expected_colors_exactly_counts_keys(self):
        self.assertEqual(self.consts["EXPECTED_COLORS"], tuple(self.data["counts"].keys()))
        self.assertEqual(sum(self.data["counts"].values()), self.data["cubes"])
    def test_event_fields_exactly_every_event(self):
        for event in self.data["events"]:
            self.assertEqual(self.consts["EVENT_FIELDS"], tuple(event.keys()))
    def test_final_fields_exactly_every_final_entry(self):
        for entry in self.data["final"].values():
            self.assertEqual(self.consts["FINAL_FIELDS"], tuple(entry.keys()))
            self.assertEqual(len(entry["pos"]), 3)
    def test_seed7_counts_consistent(self):
        d = self.data
        self.assertEqual((d["seed"], d["cubes"], d["sorted"], d["verified"]), (7, 6, 6, 6))
        self.assertEqual(len(d["events"]), d["cubes"])
        self.assertEqual(len(d["final"]), d["cubes"])
if __name__ == "__main__":
    unittest.main()
