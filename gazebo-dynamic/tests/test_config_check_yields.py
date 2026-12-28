"""config_check.py yield expressions vs CONTROL.md anchors parity (#2174)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
YIELDS = []


def yields(script):
    return [ast.unparse(n.value) if n.value else None
            for n in ast.walk(ast.parse(script))
            if isinstance(n, (ast.Yield, ast.YieldFrom))]


def errors(script, doc):
    errs = []
    if yields(script) != YIELDS:
        errs.append(f"yields drifted: {yields(script)}")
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
        self.assertTrue(errors(self.s + "\ndef _g():\n    yield 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
