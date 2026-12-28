"""config_check.py starred expressions vs CONTROL.md anchors parity (#2114)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
STARRED = []


def starred(script):
    return [ast.unparse(n.value)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Starred)]


def errors(script, doc):
    errs = []
    if starred(script) != STARRED:
        errs.append(f"starred drifted: {starred(script)}")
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
        self.assertTrue(errors(self.s + "\n_x = [*q]\n", self.d))


if __name__ == "__main__":
    unittest.main()
