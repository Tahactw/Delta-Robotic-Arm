"""Parity: run_manifest.py keys vs results/run_result.json keys (#1129).

Stdlib only; parses AST/text, never imports or executes run_manifest.py.
Manifest (input provenance) and result (run outcome) key sets are pinned
exactly, including their disjointness.
"""
import ast
import json
import os
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "run_manifest.py")
RESULT = os.path.join(ROOT, "results", "run_result.json")

MANIFEST_KEYS = ["manifest_version", "root", "files", "missing_inputs",
                 "versions", "parameters"]
RESULT_KEYS = ["counts", "sorted", "cubes", "belt", "seed", "sim_time",
               "events", "final", "verified"]


def assignments(tree):
    out = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name):
            try:
                out[node.targets[0].id] = ast.literal_eval(node.value)
            except (ValueError, SyntaxError):
                pass
    return out


class TestRunManifestResultParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(SCRIPT, encoding="utf-8") as fh:
            cls.src = fh.read()
        cls.tree = ast.parse(cls.src)
        with open(RESULT, encoding="utf-8") as fh:
            cls.result = json.load(fh)

    def test_manifest_top_keys_exact_plus_sha(self):
        # manifest_sha256 is added after the literal dict is built.
        self.assertIn('manifest["manifest_sha256"]', self.src)
        for key in MANIFEST_KEYS:
            self.assertIn(f'"{key}":', self.src)
        self.assertIn('"manifest_version": 1,', self.src)

    def test_result_keys_exact_and_disjoint(self):
        self.assertEqual(list(self.result), RESULT_KEYS)
        self.assertEqual(set(MANIFEST_KEYS) & set(RESULT_KEYS), set())
        self.assertNotIn("manifest_sha256", self.result)
        for key in RESULT_KEYS:
            self.assertNotIn(f'"{key}":', self.src.split(
                "def build_manifest")[1].split("def render")[0])

    def test_result_inputs_seeded_only(self):
        consts = assignments(self.tree)
        self.assertEqual(consts["RESULT_INPUTS"], [
            "results/run_result_seed7.json",
            "results/run_result_seed42.json",
            "results/control_log_seed7.csv",
            "results/control_log_seed42.csv",
        ])
        # The unseeded result file this test reads is not a manifest input.
        self.assertNotIn("results/run_result.json",
                         consts["RESULT_INPUTS"])
        self.assertEqual(consts["FIXED_INPUTS"], [
            "run.sh", "worlds/pickplace.sdf",
            "plugin/DeltaControl.cc", "plugin/build.sh",
        ])

    def test_param_defaults_vs_result_values(self):
        consts = assignments(self.tree)
        params = dict(consts["PARAM_ENV"])
        self.assertEqual(params["SEED"], "7")
        self.assertEqual(params["CUBES"], "6")
        self.assertEqual(params["BELT"], "0.10")
        self.assertEqual(params["N_COLORS"], "3")
        # Committed result matches those documented defaults.
        self.assertEqual(self.result["seed"], int(params["SEED"]))
        self.assertEqual(self.result["cubes"], int(params["CUBES"]))
        self.assertEqual(self.result["belt"], float(params["BELT"]))
        self.assertEqual(len(self.result["counts"]),
                         int(params["N_COLORS"]))

    def test_result_nested_key_sets(self):
        self.assertEqual(list(self.result["counts"]),
                         ["red", "green", "blue"])
        self.assertEqual(self.result["sorted"], 6)
        self.assertEqual(self.result["verified"], 6)
        for event in self.result["events"]:
            self.assertEqual(list(event),
                             ["cube", "color", "detect_x", "y", "vel", "t"])
        for name, entry in self.result["final"].items():
            self.assertEqual(list(entry), ["pos", "in_correct_box"], name)
        # Manifest file entries use a different nested key set entirely.
        self.assertIn('return {"path": rel, "size": path.stat().st_size,',
                      self.src)
        self.assertIn('"sha256": sha256_file(path)}', self.src)


if __name__ == "__main__":
    unittest.main()
