"""config_check.py tuple literals vs CONTROL.md anchors parity (#2685)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
TUPLE_SIZES = [2, 2, 2, 2, 2, 2, 2, 2, 2, 2]


def tuple_sizes(script):
    return [len(n.elts)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Tuple)]


def errors(script, doc):
    errs = []
    if tuple_sizes(script) != TUPLE_SIZES:
        errs.append(f"tuple sizes drifted: {tuple_sizes(script)}")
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
        self.assertTrue(errors(self.s + "\nq = (1, 2)\n", self.d))


if __name__ == "__main__":
    unittest.main()
