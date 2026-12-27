"""Static parity: sweep.py grid constants vs THROUGHPUT.md stated numbers (#983).

Stdlib only; parses sweep.py as AST and THROUGHPUT.md as text. Target code
is never imported or executed. Sources are pinned as-is, including the
--colors default divergence noted below.
"""
import ast
import os
import pathlib
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..")
SWEEP = os.path.join(ROOT, "scripts", "sweep.py")
DOC = os.path.join(ROOT, "THROUGHPUT.md")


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


def argparse_defaults(path):
    tree = ast.parse(pathlib.Path(path).read_text(encoding="utf-8"))
    out = {}
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "add_argument"
                and node.args
                and isinstance(node.args[0], ast.Constant)):
            for kw in node.keywords:
                if kw.arg == "default":
                    try:
                        out[node.args[0].value] = ast.literal_eval(kw.value)
                    except (ValueError, SyntaxError):
                        pass
    return out


class TestSweepThroughputParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = module_constants(SWEEP)
        cls.defaults = argparse_defaults(SWEEP)
        cls.doc = pathlib.Path(DOC).read_text(encoding="utf-8")
        match = re.search(
            r"(\d+) points, belt ([\d/]+) mm/s x mass ([\d/]+) g x\s*"
            r"arrival gap ([\d./]+) s, (\d+) cubes, (\d+) colours",
            cls.doc)
        assert match, "THROUGHPUT.md analytic-grid line not found"
        cls.grid = match.groups()

    def test_grid_constants_exact(self):
        self.assertEqual(self.consts["BELTS"], (0.100, 0.150, 0.200))
        self.assertEqual(self.consts["MASSES_G"], (50, 200, 350, 500))
        self.assertEqual(self.consts["GAPS"], (4.6, 7.57, 9.0, 11.0))

    def test_doc_grid_matches_constants(self):
        points, belts, masses, gaps, cubes, colours = self.grid
        self.assertEqual([int(x) for x in belts.split("/")],
                         [round(b * 1000) for b in self.consts["BELTS"]])
        self.assertEqual([int(x) for x in masses.split("/")],
                         list(self.consts["MASSES_G"]))
        self.assertEqual([float(x) for x in gaps.split("/")],
                         list(self.consts["GAPS"]))
        self.assertEqual(int(points),
                         len(self.consts["BELTS"])
                         * len(self.consts["MASSES_G"])
                         * len(self.consts["GAPS"]))
        self.assertEqual(int(points), 48)
        self.assertEqual((int(cubes), int(colours)), (12, 3))

    def test_argparse_defaults_vs_doc(self):
        self.assertEqual(self.defaults["--gap"], 11.0)
        self.assertEqual(self.defaults["--gap"], max(self.consts["GAPS"]))
        self.assertEqual(self.defaults["--cubes"], 12)
        self.assertEqual(self.defaults["--seed"], 7)
        # Divergence pinned: CLI default is 4 colours while the doc grid
        # and verified point state 3 colours.
        self.assertEqual(self.defaults["--colors"], 4)
        self.assertNotEqual(self.defaults["--colors"], int(self.grid[5]))

    def test_verified_point_stated_in_doc(self):
        self.assertIn("100 mm/s belt, 50 g", self.doc)
        self.assertIn("arrival gap 11.0 s, 12 cubes, 3 colours", self.doc)
        self.assertIn("12/12 verified", self.doc)
        # Verified point is the slowest belt / lightest mass / widest gap.
        self.assertEqual(min(self.consts["BELTS"]), 0.100)
        self.assertEqual(min(self.consts["MASSES_G"]), 50)
        self.assertEqual(max(self.consts["GAPS"]), 11.0)

    def test_withdrawn_point_not_in_grid_defaults(self):
        # 150 mm/s / 200 g / gap 4.6 remains a grid point (measured-failed)
        # but is not any CLI default.
        self.assertIn(0.150, self.consts["BELTS"])
        self.assertIn(200, self.consts["MASSES_G"])
        self.assertIn(4.6, self.consts["GAPS"])
        self.assertNotEqual(self.defaults["--gap"], 4.6)


if __name__ == "__main__":
    unittest.main()
