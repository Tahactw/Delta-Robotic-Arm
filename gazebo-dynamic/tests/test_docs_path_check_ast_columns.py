"""docs_path_check.py AST column offsets vs DOCS_AUDIT.md anchors parity (#3676)."""
import ast
import hashlib
import json
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
COL_COUNT = 241
MAX_COL = 100
COL_SHA256 = "a064a2972a56bc3327ff50160bc8952c04dcd69d526064938e5171c9bacd9917"
COL_HISTOGRAM = {0: 14, 3: 2, 4: 24, 6: 3, 7: 1, 8: 17, 9: 2, 10: 1, 11: 29, 12: 17, 13: 1, 14: 4, 15: 6, 16: 5, 17: 4, 18: 7, 19: 3, 20: 4, 21: 4, 22: 4, 23: 2, 24: 1, 25: 9, 26: 1, 27: 4, 28: 1, 29: 7, 30: 5, 32: 2, 33: 1, 34: 2, 35: 2, 36: 3, 37: 1, 38: 2, 39: 3, 40: 1, 41: 1, 43: 4, 44: 4, 45: 1, 46: 2, 47: 3, 49: 5, 50: 2, 51: 1, 52: 1, 57: 3, 58: 1, 60: 2, 61: 1, 67: 1, 72: 1, 73: 1, 78: 3, 80: 1, 83: 1, 84: 1, 91: 1, 100: 1}


def col_offsets(script):
    return [node.col_offset for node in ast.walk(ast.parse(script))
            if hasattr(node, "col_offset")]


def errors(script, doc):
    errs = []
    vals = col_offsets(script)
    if len(vals) != COL_COUNT:
        errs.append(f"AST column count drifted: {len(vals)}")
    if max(vals) != MAX_COL:
        errs.append("AST max column drifted; update pin deliberately")
    if hashlib.sha256(json.dumps(vals).encode()).hexdigest() != COL_SHA256:
        errs.append("AST column offsets drifted; update pin deliberately")
    if dict(sorted(Counter(vals).items())) != COL_HISTOGRAM:
        errs.append("AST column histogram drifted; update pin deliberately")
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
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
