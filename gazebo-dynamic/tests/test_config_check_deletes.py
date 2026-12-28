"""config_check.py del statements vs CONTROL.md anchors parity (#2385)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DELETES = []


def deletes(script):
    return [[ast.unparse(x) for x in n.targets]
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Delete)]


def errors(script, doc):
    errs = []
    if deletes(script) != DELETES:
        errs.append(f"deletes drifted: {deletes(script)}")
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
        self.assertTrue(errors(self.s + "\nq = 1\ndel q\n", self.d))


if __name__ == "__main__":
    unittest.main()
