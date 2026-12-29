"""config_check.py AST column widths vs CONTROL.md anchors parity (#3708)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
WIDTH_COUNT = 1220
TOP_WIDTHS = [('Assign', 93), ('Expr', 93), ('Call', 93), ('BoolOp', 92), ('Expr', 89)]
WIDTH_SHA256 = "54e4891ca392307814bbc3972a7669c6b4df1127bbc75d0a446008302c961dbc"


def col_widths(script):
    return [(type(node).__name__, node.end_col_offset - node.col_offset)
            for node in ast.walk(ast.parse(script))
            if hasattr(node, "col_offset")]


def errors(script, doc):
    errs = []
    vals = col_widths(script)
    if len(vals) != WIDTH_COUNT:
        errs.append(f"AST width count drifted: {len(vals)}")
    if sorted(vals, key=lambda x: -x[1])[:5] != TOP_WIDTHS:
        errs.append("AST top column widths drifted; update pin deliberately")
    if hashlib.sha256(json.dumps(vals).encode()).hexdigest() != WIDTH_SHA256:
        errs.append("AST column widths drifted; update pin deliberately")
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
