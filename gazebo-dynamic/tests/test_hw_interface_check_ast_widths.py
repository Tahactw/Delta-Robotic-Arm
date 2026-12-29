"""hw_interface_check.py AST column widths vs HARDWARE_INTERFACE.md anchors parity (#3707)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
WIDTH_COUNT = 500
TOP_WIDTHS = [('Assign', 100), ('Assign', 94), ('IfExp', 93), ('Call', 92), ('For', 88)]
WIDTH_SHA256 = "0a3b46d0e1732e7e6267c9acebe4a0735f56c5e91b94c520ef674397a61b5ada"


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
