"""docs_path_check.py blank lines vs DOCS_AUDIT.md anchors parity (#3163)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
BLANK_LINES = [3]


def blank_lines(script):
    return [i + 1 for i, x in enumerate(script.splitlines())
            if not x.strip()]


def errors(script, doc):
    errs = []
    if blank_lines(script) != BLANK_LINES:
        errs.append(f"blank lines drifted: {blank_lines(script)}")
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
        self.assertTrue(errors(self.s + "\n", self.d))


if __name__ == "__main__":
    unittest.main()
