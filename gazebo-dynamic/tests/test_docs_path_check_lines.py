"""docs_path_check.py physical lines vs DOCS_AUDIT.md anchors parity (#3043)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
LINE_LENGTHS = [22, 80, 0, 72, 72, 54, 3, 14, 24, 34, 86, 24, 10, 35, 31, 99, 64, 27, 84, 34, 47, 14, 79, 54, 44, 75, 31, 18, 20, 49, 46, 114, 9, 20, 44, 50, 55, 26, 41]


def line_lengths(script):
    return [len(x) for x in script.splitlines()]


def errors(script, doc):
    errs = []
    if line_lengths(script) != LINE_LENGTHS:
        errs.append(f"line lengths drifted: {line_lengths(script)}")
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
        self.assertTrue(errors(self.s + "x\n", self.d))


if __name__ == "__main__":
    unittest.main()
