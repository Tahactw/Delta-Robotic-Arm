"""Parity: analyze_results.py keys vs results/run_result.json keys (#1054).

Stdlib only; parses source as AST/text, never imports/executes it.
Pins current parity/divergence exactly; no source edits.
"""
import ast
import json
import os
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
SCRIPT = os.path.join(ROOT, "gazebo-dynamic", "scripts", "analyze_results.py")
RESULT = os.path.join(ROOT, "gazebo-dynamic", "results", "run_result.json")
SEED7 = os.path.join(ROOT, "gazebo-dynamic", "results", "run_result_seed7.json")


def constants(path):
    tree = ast.parse(open(path, encoding="utf-8").read())
    out = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            try:
                out[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                pass
    return out


class TestAnalyzeRunResultParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.const = constants(SCRIPT)
        cls.data = json.load(open(RESULT, encoding="utf-8"))
        cls.seed7 = json.load(open(SEED7, encoding="utf-8"))

    def test_required_fields_exact_order(self):
        self.assertEqual(
            self.const["REQUIRED_FIELDS"],
            ("counts", "sorted", "cubes", "belt", "seed", "sim_time",
             "events", "final", "verified"))
        self.assertEqual(tuple(self.data.keys()), self.const["REQUIRED_FIELDS"])

    def test_counts_colors_parity(self):
        self.assertEqual(self.const["EXPECTED_COLORS"], ("red", "green", "blue"))
        self.assertEqual(tuple(self.data["counts"].keys()),
                         self.const["EXPECTED_COLORS"])
        self.assertEqual(sum(self.data["counts"].values()), self.data["cubes"])

    def test_event_fields_parity(self):
        self.assertEqual(self.const["EVENT_FIELDS"],
                         ("cube", "color", "detect_x", "y", "vel", "t"))
        self.assertEqual(len(self.data["events"]), self.data["cubes"])
        for event in self.data["events"]:
            self.assertEqual(tuple(event.keys()), self.const["EVENT_FIELDS"])
            self.assertIn(event["color"], self.const["EXPECTED_COLORS"])

    def test_final_fields_parity(self):
        self.assertEqual(self.const["FINAL_FIELDS"], ("pos", "in_correct_box"))
        self.assertEqual(len(self.data["final"]), self.data["cubes"])
        for key, entry in self.data["final"].items():
            self.assertRegex(key, r"^cube_\d+_(red|green|blue)$")
            self.assertEqual(tuple(entry.keys()), self.const["FINAL_FIELDS"])
            self.assertEqual(len(entry["pos"]), 3)

    def test_unseeded_result_is_seed7_copy(self):
        # Divergence pinned: unseeded run_result.json duplicates seed7 exactly.
        self.assertEqual(self.data, self.seed7)
        self.assertEqual(self.data["seed"], 7)
        self.assertEqual(self.data["verified"], self.data["sorted"])
        self.assertEqual(self.data["verified"], self.data["cubes"])


if __name__ == "__main__":
    unittest.main()
