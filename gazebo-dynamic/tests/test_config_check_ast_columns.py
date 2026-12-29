"""config_check.py AST column offsets vs CONTROL.md anchors parity (#3678)."""
import ast
import hashlib
import json
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
COL_COUNT = 1220
MAX_COL = 94
COL_SHA256 = "e9724f443a2183efa0fb78168cbd72280c7a44dbafe307e473aceb1e17b63080"
COL_HISTOGRAM = {0: 25, 1: 1, 3: 2, 4: 132, 5: 2, 6: 1, 7: 21, 8: 120, 9: 11, 10: 7, 11: 33, 12: 46, 13: 36, 14: 21, 15: 39, 16: 20, 17: 22, 18: 30, 19: 50, 20: 24, 21: 21, 22: 24, 23: 8, 24: 26, 25: 11, 26: 17, 27: 37, 28: 17, 29: 12, 30: 22, 31: 13, 32: 10, 33: 19, 34: 6, 35: 21, 36: 7, 37: 14, 38: 9, 39: 10, 40: 23, 41: 16, 42: 12, 43: 5, 44: 9, 45: 17, 46: 6, 47: 14, 48: 5, 49: 12, 50: 5, 51: 5, 52: 1, 53: 13, 54: 7, 55: 11, 56: 13, 57: 3, 58: 7, 59: 4, 60: 9, 61: 4, 62: 5, 64: 2, 65: 8, 66: 7, 67: 5, 68: 3, 69: 2, 70: 7, 71: 3, 72: 3, 74: 3, 75: 4, 76: 3, 77: 2, 79: 2, 81: 4, 82: 2, 85: 1, 86: 1, 88: 1, 89: 2, 94: 2}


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
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
