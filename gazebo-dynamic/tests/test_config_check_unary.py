"""config_check.py unary ops vs CONTROL.md anchors parity (#2024)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
UNARY = [('Not', 'efforts'), ('Not', 'caps'), ('Not', 'sdf_seeds'), ('Not', 'math.isfinite(value)')]


def unary(script):
    return [(type(n.op).__name__, ast.unparse(n.operand))
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.UnaryOp)]


def errors(script, doc):
    errs = []
    if unary(script) != UNARY:
        errs.append(f"unary ops drifted: {unary(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = not q\n", self.d))


if __name__ == "__main__":
    unittest.main()
