"""Parity: pid_compare.py function parameter names vs PID.md anchors (#1351).

Stdlib only; parses AST/text, never imports or executes pid_compare.py.
Bench (analytic) and Gazebo (measured) layers stay separate; PD seed 42
is not claimed.
"""
import ast
import os
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "pid_compare.py")
DOC = os.path.join(ROOT, "PID.md")

PARAMS = {
    "plant_coeffs": ["payload_kg"],
    "run_step": ["ki", "payload_kg"],
    "parse_gazebo_log": ["path"],
    "main": [],
}


def function_params(tree):
    out = {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            a = node.args
            names = [x.arg for x in a.posonlyargs + a.args]
            if a.vararg:
                names.append(a.vararg.arg)
            names += [x.arg for x in a.kwonlyargs]
            if a.kwarg:
                names.append(a.kwarg.arg)
            out[node.name] = names
    return out


class TestPidCompareFunctionParamsPidParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(SCRIPT, encoding="utf-8") as fh:
            cls.src = fh.read()
        cls.tree = ast.parse(cls.src)
        with open(DOC, encoding="utf-8") as fh:
            cls.doc = fh.read()
        cls.params = function_params(cls.tree)

    def test_function_parameter_names_exact(self):
        self.assertEqual(self.params, PARAMS)
        # No defaults anywhere: ki/payload/path are always explicit,
        # and main takes no argv parameter.
        for node in self.tree.body:
            if isinstance(node, ast.FunctionDef):
                self.assertEqual(node.args.defaults, [], node.name)
                self.assertEqual(node.args.kw_defaults, [], node.name)

    def test_doc_word_presence_and_absence(self):
        self.assertRegex(self.doc, r"\bki\b")
        for name in ("payload_kg", "path"):
            self.assertNotRegex(self.doc, r"\b" + name + r"\b", name)
            self.assertNotIn(name, self.doc)
        # Doc uses prose/unit spellings for the payload parameter.
        self.assertRegex(self.doc, r"\bpayload\b")
        self.assertIn("payload 50 g", self.doc)
        self.assertIn("50 g", self.doc)

    def test_gain_and_cap_anchors(self):
        for anchor in ("kp=8, kd=0.55, ki=1.2", "hard cap 1.40",
                       "PD = same everything, `ki=0`",
                       "integral clamp ±0.03"):
            self.assertIn(anchor, self.doc)
        # ki is the only gain that is also a function parameter.
        all_params = {p for ps in PARAMS.values() for p in ps}
        self.assertEqual(all_params & {"kp", "kd", "ki"}, {"ki"})
        self.assertIn("ki sweep", self.doc)
        self.assertIn("ki 0 / 0.3 / 0.6", self.doc)

    def test_bench_layer_anchor_vs_run_step_params(self):
        self.assertIn("Layer 1 — deterministic step bench "
                      "(`scripts/pid_compare.py`)", self.doc)
        self.assertIn("results/pid_compare.{json,csv,png}", self.doc)
        self.assertEqual(self.params["run_step"], ["ki", "payload_kg"])
        self.assertEqual(self.params["plant_coeffs"], ["payload_kg"])
        for row in ("| PD, no payload |", "| PD, 50 g |",
                    "| PID, no payload |", "| PID, 50 g |"):
            self.assertIn(row, self.doc)

    def test_gazebo_layer_and_unclaimed_pd_seed42(self):
        self.assertIn("Layer 2 — Gazebo same-scenario seed gates", self.doc)
        self.assertIn("Seeds 7 and 42, 6 cubes, belt 0.10", self.doc)
        self.assertIn("| PD seed 42 | interrupted by VM restart, "
                      "not claimed |", self.doc)
        self.assertEqual(self.params["parse_gazebo_log"], ["path"])
        # No seed/belt parameter exists in pid_compare.py functions.
        all_params = {p for ps in PARAMS.values() for p in ps}
        self.assertNotIn("seed", all_params)
        self.assertNotIn("belt", all_params)


if __name__ == "__main__":
    unittest.main()
