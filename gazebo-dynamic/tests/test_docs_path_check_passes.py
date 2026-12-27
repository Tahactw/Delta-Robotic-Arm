"""docs_path_check.py pass statements vs DOCS_AUDIT.md anchors parity (#2352)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
PASSES = 0


def passes(script):
    return sum(isinstance(n, ast.Pass) for n in ast.walk(ast.parse(script)))


def errors(script, doc):
    errs = []
    if passes(script) != PASSES:
        errs.append(f"passes drifted: {passes(script)}")
    if "docs_path_check" in doc:
        errs.append("DOCS_AUDIT.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/docs_path_check.py").read_text()
        self.d = (GD / "DOCS_AUDIT.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\ndef _g():\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
