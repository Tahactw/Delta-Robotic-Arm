"""Parity: THROUGHPUT.md metric anchors vs sweep.py output names (#1127).

Stdlib only; parses text/AST, never imports or executes sweep.py.
Analytic vs measured layers stay labelled as in the doc; no new numbers.
"""
import ast
import os
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..")
DOC = os.path.join(ROOT, "THROUGHPUT.md")
SWEEP = os.path.join(ROOT, "scripts", "sweep.py")

ROW_KEYS = ["source", "seed", "belt_speed_mm_s", "cube_mass_g",
            "arrival_gap_s", "cubes", "n_colors", "status", "verified",
            "verified_pct", "failures", "sim_time_s", "cycle_s_per_cube",
            "torque_saturation_pct", "closure_error_mm", "wall_s"]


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


def dict_keys_in(tree, func_name, var_name):
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name == func_name:
            for sub in ast.walk(node):
                if isinstance(sub, ast.Assign) and \
                        any(isinstance(t, ast.Name) and t.id == var_name
                            for t in sub.targets) and \
                        isinstance(sub.value, ast.Dict):
                    return [k.value for k in sub.value.keys]
    return None


def argparse_defaults(tree):
    out = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) \
                and node.func.attr == "add_argument" and node.args:
            flag = node.args[0].value
            for kw in node.keywords:
                if kw.arg == "default":
                    out[flag] = ast.literal_eval(kw.value)
    return out


class TestThroughputSweepParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(DOC, encoding="utf-8") as fh:
            cls.doc = fh.read()
        with open(SWEEP, encoding="utf-8") as fh:
            cls.src = fh.read()
        cls.tree = ast.parse(cls.src)

    def test_grid_constants_match_doc_anchor(self):
        consts = assignments(self.tree)
        self.assertEqual(consts["BELTS"], (0.100, 0.150, 0.200))
        self.assertEqual(consts["MASSES_G"], (50, 200, 350, 500))
        self.assertEqual(consts["GAPS"], (4.6, 7.57, 9.0, 11.0))
        self.assertIn("48 points, belt 100/150/200 mm/s x mass "
                      "50/200/350/500 g x", self.doc)
        self.assertIn("arrival gap 4.6/7.57/9.0/11.0 s, 12 cubes, "
                      "3 colours", self.doc)
        self.assertEqual(len(consts["BELTS"]) * len(consts["MASSES_G"])
                         * len(consts["GAPS"]), 48)

    def test_row_output_names_exact(self):
        self.assertEqual(dict_keys_in(self.tree, "run_point", "row"),
                         ROW_KEYS)
        # CSV header is derived from the first row, no literal header list.
        self.assertIn("fields = list(rows[0].keys())", self.src)

    def test_verified_point_anchors_vs_defaults_divergence(self):
        # Doc measured-verified point (Dash gate 2026-12-25): 100 mm/s,
        # 50 g, gap 11.0, 12 cubes, 3 colours, 12/12, cycle 10.36,
        # saturation 0.79%.
        self.assertIn("MEASURED-VERIFIED 12/12", self.doc)
        self.assertIn("cycle 10.36 s/cube", self.doc)
        self.assertIn("saturation 0.79%", self.doc)
        self.assertIn("100 mm/s belt, 50 g,", self.doc)
        self.assertIn("arrival gap 11.0 s, 12 cubes, 3 colours", self.doc)
        defaults = argparse_defaults(self.tree)
        self.assertEqual(defaults["--gap"], 11.0)
        self.assertEqual(defaults["--cubes"], 12)
        self.assertEqual(defaults["--seed"], 7)
        # Pinned divergence: CLI --colors defaults to 4, doc point is 3
        # (quick mode takes colours from scenario.REGATE, not the flag).
        self.assertEqual(defaults["--colors"], 4)
        self.assertIn('r["n_colors"]', self.src)

    def test_metric_names_in_doc_vs_row_keys(self):
        # Doc prose names map to row keys; prose-only names stay prose.
        for prose, key in [("cycle", "cycle_s_per_cube"),
                           ("saturation", "torque_saturation_pct"),
                           ("closure", "closure_error_mm"),
                           ("verified", "verified")]:
            self.assertIn(prose, self.doc)
            self.assertIn(key, ROW_KEYS)
        # Withdrawn analytic claim stays withdrawn in the doc.
        self.assertIn("13.0 cubes/min claim are withdrawn", self.doc)
        self.assertNotIn("cubes_per_min", ROW_KEYS)

    def test_measured_cycle_anchor_labelled(self):
        self.assertIn("measured effective", self.doc)
        self.assertIn("cycle 8.73 s", self.doc)
        # sweep analytic print anchors to the same measured 8.73 s cycle.
        self.assertIn("measured 8.73 s effective", self.src)
        self.assertIsNotNone(re.search(r"seeds 7\+42 6/6", self.doc))


if __name__ == "__main__":
    unittest.main()
