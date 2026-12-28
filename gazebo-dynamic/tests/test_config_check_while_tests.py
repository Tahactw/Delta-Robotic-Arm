"""config_check.py while loops vs CONTROL.md anchors parity (#2535)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
WHILE_TESTS = []


def while_tests(script):
    return [ast.unparse(n.test)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.While)]


def errors(script, doc):
    errs = []
    if while_tests(script) != WHILE_TESTS:
        errs.append(f"while tests drifted: {while_tests(script)}")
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
        self.assertTrue(errors(self.s + "\nwhile q:\n    break\n", self.d))


if __name__ == "__main__":
    unittest.main()
