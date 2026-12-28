"""Parity: seed_gate.py function parameter names vs RUNBOOK.md anchors (#1350).

Stdlib only; parses AST/text, never imports or executes seed_gate.py.
"""
import ast
import os
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..")
SCRIPT = os.path.join(ROOT, "scripts", "seed_gate.py")
DOC = os.path.join(ROOT, "RUNBOOK.md")

PARAMS = {
    "_require_int": ["data", "key", "path"],
    "load_run_result": ["results_dir", "seed"],
    "_parse_finite": ["raw", "path", "column", "row_number"],
    "load_control_log": ["results_dir", "seed", "cap"],
    "evaluate_seed": ["results_dir", "seed", "thresholds"],
    "evaluate": ["results_dir", "seeds", "thresholds"],
    "render_text": ["results", "thresholds"],
    "_write_fixture": ["directory", "seed", "cubes", "sorted_cubes",
                       "verified", "closure", "taus", "result_text",
                       "write_result", "write_log"],
    "run_self_test": [],
    "parse_seeds": ["raw"],
    "build_parser": [],
    "main": ["argv"],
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


class TestSeedGateFunctionParamsRunbookParity(unittest.TestCase):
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
        # _write_fixture: seed positional-or-keyword default 7, rest kwonly.
        for node in self.tree.body:
            if isinstance(node, ast.FunctionDef) and node.name == "_write_fixture":
                self.assertEqual([ast.literal_eval(x)
                                  for x in node.args.defaults], [7])
                self.assertEqual(
                    [ast.literal_eval(x) if x is not None else None
                     for x in node.args.kw_defaults],
                    [6, 6, 6, (0.2, 0.3, 0.4), (0.1, 0.2, 0.3),
                     None, True, True])

    def test_doc_word_presence_and_absence(self):
        present = {"closure", "cubes", "results", "seed", "seeds", "verified"}
        all_params = {p for ps in PARAMS.values() for p in ps}
        absent = all_params - present
        self.assertEqual(absent, {
            "argv", "cap", "column", "data", "directory", "key", "path",
            "raw", "result_text", "results_dir", "row_number",
            "sorted_cubes", "taus", "thresholds", "write_log",
            "write_result"})
        for name in present:
            self.assertRegex(self.doc, r"\b" + re.escape(name) + r"\b", name)
        for name in absent:
            self.assertNotRegex(self.doc, r"\b" + re.escape(name) + r"\b", name)

    def test_runbook_env_anchors_vs_params(self):
        for anchor in ("SEED=7, CUBES=6, BELT=0.10", "SEED=42",
                       "`SEED`", "`CUBES`", "`BELT`"):
            self.assertIn(anchor, self.doc)
        # seed/cubes params exist; belt has no seed_gate parameter at all.
        all_params = {p for ps in PARAMS.values() for p in ps}
        self.assertIn("seed", all_params)
        self.assertIn("cubes", all_params)
        self.assertNotIn("belt", all_params)
        self.assertIn("results/run_result_seed7.json", self.doc)
        self.assertIn("results/run_result_seed42.json", self.doc)
        self.assertNotIn("seed_gate", self.doc)

    def test_thresholds_and_cap_params_have_no_doc_anchor(self):
        for func in ("evaluate_seed", "evaluate", "render_text"):
            self.assertIn("thresholds", self.params[func])
        self.assertIn("cap", self.params["load_control_log"])
        self.assertIn("DEFAULT_CAP = 1.40", self.src)
        self.assertIn("DEFAULT_SEEDS = (7, 42)", self.src)
        # RUNBOOK anchors the cap value (1.40 N·m) but never the
        # parameter names thresholds/cap.
        self.assertNotRegex(self.doc, r"\bthresholds\b")
        self.assertNotRegex(self.doc, r"\bcap\b")
        self.assertIn("1.40 N·m", self.doc)

    def test_success_criteria_vs_fixture_defaults(self):
        self.assertIn("verified == 6", self.doc)
        self.assertIn("sorted == 6", self.doc)
        self.assertIn("cubes == 6", self.doc)
        self.assertIn("seeds", self.doc)
        self.assertIn("6/6 verified", self.doc)
        # Fixture defaults mirror the 6/6 criterion; sorted_cubes is the
        # parameter spelling where the doc/result key is `sorted`.
        self.assertIn("sorted_cubes", self.params["_write_fixture"])
        self.assertNotRegex(self.doc, r"\bsorted_cubes\b")
        self.assertRegex(self.doc, r"\bsorted\b")


if __name__ == "__main__":
    unittest.main()
