"""Static contract: graphs-A4 README standard vs checker (Issue #443).

Parses check_png_export.py by AST/text only (never imports/executes it)
and pins the README-stated export standard against its constants.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
README = ROOT / "octave-pid-a" / "graphs-A4" / "README-A4.md"
CHECKER = ROOT / "octave-pid-a" / "graphs-A4" / "check_png_export.py"


def checker_constants():
    tree = ast.parse(CHECKER.read_text(encoding="utf-8"))
    for n in tree.body:
        if isinstance(n, ast.Assign) and len(n.targets) == 1 \
                and isinstance(n.targets[0], ast.Tuple):
            names = [e.id for e in n.targets[0].elts]
            if names == ["MIN_W", "MIN_H", "MIN_DPI", "MIN_BYTES"]:
                values = [ast.literal_eval(e) if not isinstance(e, ast.BinOp)
                          else eval(compile(ast.Expression(e), "<c>", "eval"))
                          for e in n.value.elts]
                return dict(zip(names, values))
    raise AssertionError("MIN_* constants assignment not found")


class GraphsA4Contract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.readme = README.read_text(encoding="utf-8")
        cls.consts = checker_constants()

    def test_checker_constants_pinned(self):
        self.assertEqual(self.consts, {"MIN_W": 1600, "MIN_H": 1000,
                                       "MIN_DPI": 200,
                                       "MIN_BYTES": 10 * 1024})

    def test_readme_standard_meets_checker_minimums(self):
        # README export standard: 300 dpi, >= 3000 x 1875 px.
        self.assertIn("300 dpi", self.readme)
        self.assertIn("3000 x 1875", self.readme)
        self.assertGreaterEqual(3000, self.consts["MIN_W"])
        self.assertGreaterEqual(1875, self.consts["MIN_H"])
        self.assertGreaterEqual(300, self.consts["MIN_DPI"])
        for phrase in ("10 x 6.25 in", "DejaVu Sans >= 11 pt",
                       "grid alpha 0.25", "linewidth >= 1.8",
                       "Titles <= ~85 chars", "1.40 N*m cap"):
            self.assertIn(phrase, self.readme)

    def test_referenced_paths_exist(self):
        self.assertIn("gazebo-dynamic/results/pid_compare.png", self.readme)
        self.assertTrue(
            (ROOT / "gazebo-dynamic/results/pid_compare.png").exists())
        self.assertIn(
            "python3 octave-pid-a/graphs-A4/check_png_export.py", self.readme)
        self.assertTrue(CHECKER.exists())
        self.assertTrue(
            (ROOT / "octave-pid-a/graphs-A4/delta_export_png.m").exists())


if __name__ == "__main__":
    unittest.main()
