"""config_check.py slices vs CONTROL.md anchors parity (#2084)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SLICES = []


def slices(script):
    return [(ast.unparse(n.lower) if n.lower else None,
             ast.unparse(n.upper) if n.upper else None,
             ast.unparse(n.step) if n.step else None)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Slice)]


def errors(script, doc):
    errs = []
    if slices(script) != SLICES:
        errs.append(f"slices drifted: {slices(script)}")
    if "config_check" in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/config_check.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\n_x = q[1:]\n", self.d))


if __name__ == "__main__":
    unittest.main()
