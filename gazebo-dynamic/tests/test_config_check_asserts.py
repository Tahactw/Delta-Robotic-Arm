"""config_check.py assert statements vs CONTROL.md anchors parity (#1666)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
ASSERTS = []


def asserts(script):
    return [ast.unparse(n.test) for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Assert)]


def errors(script, doc):
    errs = []
    if asserts(script) != ASSERTS:
        errs.append(f"asserts drifted: {asserts(script)}")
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
        self.assertTrue(errors(self.s + "\nassert True\n", self.d))


if __name__ == "__main__":
    unittest.main()
