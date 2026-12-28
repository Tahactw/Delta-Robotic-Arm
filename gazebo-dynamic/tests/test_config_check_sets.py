"""config_check.py set literals vs CONTROL.md anchors parity (#2775)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SET_SIZES = [2, 2]


def set_sizes(script):
    return [len(n.elts)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Set)]


def errors(script, doc):
    errs = []
    if set_sizes(script) != SET_SIZES:
        errs.append(f"set sizes drifted: {set_sizes(script)}")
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
        self.assertTrue(errors(self.s + "\nq = {1}\n", self.d))


if __name__ == "__main__":
    unittest.main()
