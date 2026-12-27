"""Parity: sweep.py function parameter names vs THROUGHPUT.md anchors (#1349).

Stdlib only; parses AST/text, never imports or executes sweep.py.
Analytic and measured layers stay labelled as in the doc.
"""
import ast
import os
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..")
SWEEP = os.path.join(ROOT, "scripts", "sweep.py")
DOC = os.path.join(ROOT, "THROUGHPUT.md")

PARAMS = {
    "write_csv": ["path", "rows"],
    "analytic": ["out"],
    "preflight_point": ["belt", "mass_g", "gap", "cubes", "n_colors"],
    "run_point": ["belt", "mass_g", "gap", "seed", "cubes", "timeout_s",
                  "n_colors", "force"],
    "gazebo": ["args"],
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


def defaults(tree, func):
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == func:
            names = [x.arg for x in node.args.posonlyargs + node.args.args]
            vals = [ast.literal_eval(x) for x in node.args.defaults]
            return dict(zip(names[-len(vals):], vals)) if vals else {}
    raise AssertionError(func)


class TestSweepFunctionParamsThroughputParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(SWEEP, encoding="utf-8") as fh:
            cls.tree = ast.parse(fh.read())
        with open(DOC, encoding="utf-8") as fh:
            cls.doc = fh.read()
        cls.params = function_params(cls.tree)

    def test_function_parameter_names_exact(self):
        self.assertEqual(self.params, PARAMS)
        self.assertEqual(defaults(self.tree, "run_point"),
                         {"n_colors": 4, "force": False})
        self.assertEqual(defaults(self.tree, "main"), {"argv": None})

    def test_doc_word_presence_and_absence(self):
        present = {"args", "belt", "cubes", "force", "gap", "out", "seed"}
        absent = {"argv", "mass_g", "n_colors", "path", "rows", "timeout_s"}
        all_params = {p for ps in PARAMS.values() for p in ps}
        self.assertEqual(present | absent, all_params)
        for name in present:
            self.assertRegex(self.doc, r"\b" + re.escape(name) + r"\b", name)
        for name in absent:
            self.assertNotRegex(self.doc, r"\b" + re.escape(name) + r"\b", name)

    def test_env_knob_spellings_diverge_from_params(self):
        for knob in ("CUBES", "BELT_SPEED", "ARRIVAL_GAP_S", "N_COLORS=4",
                     "CUBE_MASS_G"):
            self.assertIn(knob, self.doc)
        self.assertIn("spacing = belt × gap", self.doc)
        # Doc uses env/prose spellings, never the snake_case parameters.
        for param in ("mass_g", "n_colors", "timeout_s"):
            self.assertNotIn(param, self.doc)

    def test_verified_point_anchors_vs_run_point_defaults(self):
        for anchor in ("100 mm/s belt, 50 g", "arrival gap 11.0 s, 12 cubes, "
                       "3 colours", "12/12 verified", "cycle 10.36 s/cube",
                       "saturation 0.79%"):
            self.assertIn(anchor, self.doc)
        # Divergence pinned: doc verified point is 3 colours, while
        # run_point defaults n_colors=4; force defaults off, --force opts in.
        self.assertEqual(defaults(self.tree, "run_point")["n_colors"], 4)
        self.assertIn("`--force` overrides", self.doc)
        self.assertIn("13.0 cubes/min claim are withdrawn", self.doc)

    def test_analytic_grid_anchor_vs_preflight_params(self):
        self.assertIn("48 points, belt 100/150/200 mm/s x mass "
                      "50/200/350/500 g x", self.doc)
        self.assertIn("arrival gap 4.6/7.57/9.0/11.0 s, 12 cubes, "
                      "3 colours", self.doc)
        self.assertEqual(self.params["preflight_point"],
                         ["belt", "mass_g", "gap", "cubes", "n_colors"])
        # seed/timeout only enter at run_point, not preflight.
        self.assertNotIn("seed", self.params["preflight_point"])
        self.assertIn("timeout_s", self.params["run_point"])


if __name__ == "__main__":
    unittest.main()
