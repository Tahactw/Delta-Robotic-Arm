"""docs_path_check.py identifier finals vs DOCS_AUDIT.md anchors parity (#3916)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
FINAL_HISTOGRAM = {'D': 2, 'N': 2, 'T': 2, '_': 2, 'a': 2, 'c': 8, 'd': 7, 'e': 8, 'g': 4, 'h': 10, 'k': 10, 'l': 8, 'n': 6, 'p': 1, 's': 13, 't': 19, 'v': 6}


def identifier_finals(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value[-1])
    return out


def errors(script, doc):
    errs = []
    vals = identifier_finals(script)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if dict(sorted(Counter(vals).items())) != FINAL_HISTOGRAM:
        errs.append("identifier final histogram drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
