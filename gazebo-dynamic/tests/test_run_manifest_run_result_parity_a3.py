"""Static parity: run_manifest.py field names vs run_result.json keys (#985).

Stdlib only; parses run_manifest.py as AST and run_result.json as JSON.
Target code is never imported or executed. Divergence is pinned exactly:
the manifest schema and the result schema share no top-level key names.
"""
import ast
import json
import os
import pathlib
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "run_manifest.py")
RESULT = os.path.join(ROOT, "results", "run_result.json")


def module_constants(path):
    tree = ast.parse(pathlib.Path(path).read_text(encoding="utf-8"))
    out = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            target = node.targets[0]
            if isinstance(target, ast.Name):
                try:
                    out[target.id] = ast.literal_eval(node.value)
                except (ValueError, SyntaxError):
                    pass
    return out


def manifest_dict_keys(path):
    """Keys of the dict literal assigned to `manifest` in build_manifest."""
    tree = ast.parse(pathlib.Path(path).read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if (isinstance(node, ast.Assign)
                and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id == "manifest"
                and isinstance(node.value, ast.Dict)):
            return [k.value for k in node.value.keys
                    if isinstance(k, ast.Constant)]
    raise AssertionError("manifest dict literal not found")


class TestRunManifestRunResultParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = module_constants(SCRIPT)
        cls.text = pathlib.Path(SCRIPT).read_text(encoding="utf-8")
        cls.result = json.loads(pathlib.Path(RESULT).read_text(encoding="utf-8"))
        cls.manifest_keys = manifest_dict_keys(SCRIPT)

    def test_run_result_key_set_exact(self):
        self.assertEqual(list(self.result.keys()),
                         ["counts", "sorted", "cubes", "belt", "seed",
                          "sim_time", "events", "final", "verified"])
        self.assertEqual(sorted(self.result["counts"].keys()),
                         ["blue", "green", "red"])
        self.assertEqual((self.result["seed"], self.result["cubes"],
                          self.result["belt"]), (7, 6, 0.1))

    def test_manifest_key_set_exact_and_disjoint(self):
        self.assertEqual(self.manifest_keys,
                         ["manifest_version", "root", "files",
                          "missing_inputs", "versions", "parameters"])
        self.assertIn('manifest["manifest_sha256"]', self.text)
        manifest_all = set(self.manifest_keys) | {"manifest_sha256"}
        self.assertEqual(manifest_all & set(self.result.keys()), set())

    def test_result_inputs_exclude_unseeded_result(self):
        # Divergence pinned: manifest hashes the seeded result files only;
        # results/run_result.json itself is not a manifest input.
        self.assertEqual(self.consts["RESULT_INPUTS"],
                         ["results/run_result_seed7.json",
                          "results/run_result_seed42.json",
                          "results/control_log_seed7.csv",
                          "results/control_log_seed42.csv"])
        self.assertNotIn("results/run_result.json",
                         self.consts["RESULT_INPUTS"])

    def test_param_env_names_and_defaults(self):
        params = dict(self.consts["PARAM_ENV"])
        self.assertEqual(list(params.keys()),
                         ["SEED", "CUBES", "BELT_SPEED", "BELT", "N_COLORS",
                          "CUBE_MASS_G", "CUBE_SIZE_MM", "MIXED_SIZES",
                          "ARRIVAL_GAP_S", "SPACING_JITTER", "SPEED_SCALE"])
        # Uppercase env names vs lowercase result keys; values agree.
        self.assertEqual(int(params["SEED"]), self.result["seed"])
        self.assertEqual(int(params["CUBES"]), self.result["cubes"])
        self.assertEqual(float(params["BELT"]), self.result["belt"])
        self.assertIsNone(params["BELT_SPEED"])
        self.assertEqual(params["N_COLORS"], "3")

    def test_fixed_inputs_exact(self):
        self.assertEqual(self.consts["FIXED_INPUTS"],
                         ["run.sh", "worlds/pickplace.sdf",
                          "plugin/DeltaControl.cc", "plugin/build.sh"])


if __name__ == "__main__":
    unittest.main()
