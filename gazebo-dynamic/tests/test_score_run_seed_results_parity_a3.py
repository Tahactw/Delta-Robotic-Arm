"""Parity: score_run.py keys vs run_result_seed7/42.json keys (#1056).

Stdlib only; parses source as AST/text, never imports/executes it.
Pins current parity/divergence exactly; no source edits.
"""
import ast
import json
import os
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
SCRIPT = os.path.join(ROOT, "gazebo-dynamic", "scripts", "score_run.py")
SEED7 = os.path.join(ROOT, "gazebo-dynamic", "results", "run_result_seed7.json")
SEED42 = os.path.join(ROOT, "gazebo-dynamic", "results", "run_result_seed42.json")
RESULT_KEYS = ("counts", "sorted", "cubes", "belt", "seed", "sim_time",
               "events", "final", "verified")


def dict_keys_and_strings(path):
    tree = ast.parse(open(path, encoding="utf-8").read())
    dict_keys, strings = set(), set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Dict):
            for key in node.keys:
                if isinstance(key, ast.Constant) and isinstance(key.value, str):
                    dict_keys.add(key.value)
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            strings.add(node.value)
    return dict_keys, strings


class TestScoreRunSeedResultsParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dict_keys, cls.strings = dict_keys_and_strings(SCRIPT)
        cls.seed7 = json.load(open(SEED7, encoding="utf-8"))
        cls.seed42 = json.load(open(SEED42, encoding="utf-8"))

    def test_seed_result_key_sets_identical(self):
        self.assertEqual(tuple(self.seed7.keys()), RESULT_KEYS)
        self.assertEqual(tuple(self.seed42.keys()), RESULT_KEYS)
        self.assertEqual(self.seed7["seed"], 7)
        self.assertEqual(self.seed42["seed"], 42)

    def test_score_reads_only_final_and_sim_time(self):
        # Of the result keys, score() consumes final + sim_time directly;
        # counts/sorted/belt/seed/events/verified are not read as keys.
        self.assertIn("final", self.strings)
        self.assertIn("sim_time", self.strings)
        for unread in ("counts", "sorted", "belt", "events"):
            self.assertNotIn(unread, self.dict_keys)
        # verified/cubes appear only as score output keys, not input reads.
        self.assertIn("verified", self.dict_keys)
        self.assertIn("cubes", self.dict_keys)

    def test_score_output_keys_diverge(self):
        output = {"cubes", "verified", "verified_pct", "failures",
                  "sim_time_s", "cycle_s_per_cube", "torque_saturation_pct",
                  "closure_error_mm", "per_cube"}
        self.assertTrue(output <= self.dict_keys)
        # Only cubes/verified coincide with result keys; sim_time is
        # renamed sim_time_s on output.
        self.assertEqual(output & set(RESULT_KEYS), {"cubes", "verified"})
        self.assertIn("sim_time_s", output)
        self.assertNotIn("sim_time", output)

    def test_final_entry_pos_parity(self):
        self.assertIn("pos", self.strings)
        for data in (self.seed7, self.seed42):
            self.assertEqual(len(data["final"]), data["cubes"])
            for entry in data["final"].values():
                self.assertEqual(tuple(entry.keys()), ("pos", "in_correct_box"))
                self.assertEqual(len(entry["pos"]), 3)
        # in_correct_box is present in results but never read by score_run.
        self.assertNotIn("in_correct_box", self.strings)

    def test_seed_values_agree_except_seed_and_time(self):
        for key in ("counts", "sorted", "cubes", "belt", "verified"):
            self.assertEqual(self.seed7[key], self.seed42[key], key)
        self.assertNotEqual(self.seed7["sim_time"], self.seed42["sim_time"])
        self.assertEqual(
            [tuple(e.keys()) for e in self.seed7["events"]],
            [tuple(e.keys()) for e in self.seed42["events"]])


if __name__ == "__main__":
    unittest.main()
