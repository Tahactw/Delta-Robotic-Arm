"""hw_interface_check.py AST column offsets vs HARDWARE_INTERFACE.md anchors parity (#3677)."""
import ast
import hashlib
import json
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
COL_COUNT = 500
MAX_COL = 94
COL_SHA256 = "70c9ab62c7f0330d7beab9bdf61dce935b77b089a7ec38a1eaf29a577e419f2b"
COL_HISTOGRAM = {0: 14, 3: 2, 4: 56, 6: 1, 7: 26, 8: 42, 9: 2, 10: 4, 11: 42, 12: 24, 13: 27, 14: 8, 15: 4, 16: 9, 17: 3, 18: 2, 19: 14, 20: 5, 21: 10, 22: 13, 23: 13, 24: 13, 25: 5, 26: 8, 27: 2, 28: 5, 29: 4, 30: 5, 31: 5, 32: 6, 33: 4, 34: 2, 35: 9, 36: 8, 37: 3, 38: 14, 39: 8, 40: 7, 41: 6, 42: 3, 43: 4, 44: 5, 45: 4, 46: 3, 47: 2, 48: 1, 49: 4, 50: 3, 51: 4, 52: 2, 53: 2, 54: 3, 55: 1, 56: 2, 57: 1, 58: 3, 59: 1, 60: 2, 62: 1, 64: 1, 65: 4, 66: 1, 68: 1, 70: 1, 71: 1, 76: 1, 79: 1, 84: 1, 85: 1, 94: 1}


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
    if "hw_interface_check" not in doc:
        errs.append("HARDWARE_INTERFACE.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/hw_interface_check.py").read_text()
        self.d = (GD / "HARDWARE_INTERFACE.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nq = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
