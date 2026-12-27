"""config_check.py comprehension targets vs CONTROL.md anchors parity (#1713)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
TARGETS = ['c', 'c', 'e', 'c', 's']


def targets(script):
    return [ast.unparse(n.target) for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.comprehension)]


def errors(script, doc):
    errs = []
    if targets(script) != TARGETS:
        errs.append(f"comprehension targets drifted: {targets(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = [z for z in range(3)]\n", self.d))


if __name__ == "__main__":
    unittest.main()
