"""check_png_export.py vs delta_export_png.m size/dpi parity (#913).

Cross-file parity/divergence pin, AST/text only; neither file is
imported or executed and no runtime behaviour is asserted.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "octave-pid-a" / "graphs-A4"
CHECKER = DIR / "check_png_export.py"
EXPORTER = DIR / "delta_export_png.m"


def checker_constants():
    tree = ast.parse(CHECKER.read_text(encoding="utf-8"))
    consts = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Tuple):
            names = [e.id for e in n.targets[0].elts]
            if names == ["MIN_W", "MIN_H", "MIN_DPI", "MIN_BYTES"]:
                for name, elt in zip(names, n.value.elts):
                    consts[name] = eval(compile(ast.Expression(elt),
                                                 "<c>", "eval"))
    return tree, consts


class ExporterCheckerParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tree, cls.consts = checker_constants()
        cls.exporter = EXPORTER.read_text(encoding="utf-8")
        cls.checker_text = CHECKER.read_text(encoding="utf-8")

    def test_exporter_standard_3000x1875_at_300dpi(self):
        self.assertIn('"papersize", [10, 6.25]', self.exporter)
        self.assertIn('"paperposition", [0, 0, 10, 6.25]', self.exporter)
        self.assertIn('print (fig, filename, "-dpng", "-r300")',
                      self.exporter)
        self.assertIn("10x6.25 in at 300 dpi (>=3000x1875 px)",
                      self.exporter)
        # 10 in * 300 dpi = 3000 px; 6.25 in * 300 dpi = 1875 px.
        self.assertEqual((10 * 300, int(6.25 * 300)), (3000, 1875))

    def test_checker_agrees_on_target_and_synthetic(self):
        doc = ast.get_docstring(self.tree) or ""
        self.assertIn("dimensions >= 1600x1000", doc)
        self.assertIn("300 target", doc)
        self.assertIn("-r300", doc)
        # Self-test synthetic good PNG is exactly exporter size/dpi.
        self.assertIn("_synthetic_png(3000, 1875, 300)",
                      self.checker_text)

    def test_divergence_minimums_below_exporter_standard(self):
        # Pinned divergence: checker floors are lower than the exporter
        # standard, so checker PASS alone does not prove 3000x1875/300.
        self.assertEqual(self.consts, {"MIN_W": 1600, "MIN_H": 1000,
                                       "MIN_DPI": 200,
                                       "MIN_BYTES": 10 * 1024})
        self.assertLess(self.consts["MIN_W"], 3000)
        self.assertLess(self.consts["MIN_H"], 1875)
        self.assertLess(self.consts["MIN_DPI"], 300)


if __name__ == "__main__":
    unittest.main()
