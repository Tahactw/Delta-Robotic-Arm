"""Cross-file parity: score_run.py fields/thresholds vs run_result.json (#911).

Static only (AST + JSON parse); score code is not imported or executed.
Pins current schema agreement/divergence, not runtime behaviour.
"""
import ast
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PY = ROOT / "gazebo-dynamic" / "scripts" / "score_run.py"
JSON_PATH = ROOT / "gazebo-dynamic" / "results" / "run_result.json"


def py_surface():
    tree = ast.parse(PY.read_text(encoding="utf-8"))
    subscripts, gets, numbers, return_keys = set(), set(), set(), set()
    strings = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Subscript) and isinstance(
                node.slice, ast.Constant) and isinstance(
                node.slice.value, str):
            subscripts.add(node.slice.value)
        if isinstance(node, ast.Call) and isinstance(
                node.func, ast.Attribute) and node.func.attr == "get" \
                and node.args and isinstance(node.args[0], ast.Constant):
            gets.add(node.args[0].value)
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            strings.add(node.value)
        if isinstance(node, ast.Constant) and isinstance(
                node.value, (int, float)):
            numbers.add(node.value)
        if isinstance(node, ast.Return) and isinstance(
                node.value, ast.Dict):
            return_keys.update(k.value for k in node.value.keys
                               if isinstance(k, ast.Constant))
    return subscripts, gets, numbers, return_keys, strings


class TestScoreRunResultParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        (cls.subscripts, cls.gets, cls.numbers,
         cls.return_keys, cls.strings) = py_surface()
        cls.data = json.loads(JSON_PATH.read_text(encoding="utf-8"))

    def test_result_schema_pinned(self):
        self.assertEqual(set(self.data),
                         {"counts", "sorted", "cubes", "belt", "seed",
                          "sim_time", "events", "final", "verified"})
        for entry in self.data["final"].values():
            self.assertEqual(set(entry), {"pos", "in_correct_box"})
            self.assertEqual(len(entry["pos"]), 3)
        for event in self.data["events"]:
            self.assertEqual(set(event),
                             {"cube", "color", "detect_x", "y", "vel",
                              "t"})

    def test_accessed_keys_agree_where_present(self):
        # Keys score_run reads from the summary that exist in the file.
        self.assertTrue({"final", "sim_time"} <= self.gets)
        self.assertTrue({"final", "sim_time"} <= set(self.data))
        self.assertIn("pos", self.gets)
        # Manifest-only keys it subscripts are NOT in run_result.json.
        self.assertTrue({"boxes", "stream", "size_m", "color", "name",
                         "width_m", "x", "y"} <= self.strings)
        self.assertEqual(self.subscripts & set(self.data), set())

    def test_unread_result_keys_divergence(self):
        read = self.gets | self.subscripts
        unread = set(self.data) - read
        self.assertEqual(unread, {"counts", "sorted", "cubes", "belt",
                                  "seed", "events"})
        # Controller's own verdict is never trusted/read by the scorer.
        self.assertNotIn("in_correct_box", read)

    def test_output_keys_and_thresholds_pinned(self):
        self.assertEqual(self.return_keys,
                         {"cubes", "verified", "verified_pct",
                          "failures", "sim_time_s", "cycle_s_per_cube",
                          "torque_saturation_pct", "closure_error_mm",
                          "per_cube"})
        # Saturation threshold, belt-height windows, z slack/layer cap.
        for value in (1.399, 0.10, 0.02, 0.016, 2.85, 0.15):
            self.assertIn(value, self.numbers)
        self.assertTrue({"tau0", "tau1", "tau2", "closure_mm"}
                        <= self.strings)


if __name__ == "__main__":
    unittest.main()
