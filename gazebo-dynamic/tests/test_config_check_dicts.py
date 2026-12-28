"""config_check.py dict literals vs CONTROL.md anchors parity (#2745)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DICT_SIZES = [4, 3, 4, 4, 3, 4, 2]


def dict_sizes(script):
    return [len(n.keys)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.Dict)]


def errors(script, doc):
    errs = []
    if dict_sizes(script) != DICT_SIZES:
        errs.append(f"dict sizes drifted: {dict_sizes(script)}")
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
        self.assertTrue(errors(self.s + "\nq = {1: 2}\n", self.d))


if __name__ == "__main__":
    unittest.main()
