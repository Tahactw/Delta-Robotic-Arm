"""docs_path_check.py AST column widths vs DOCS_AUDIT.md anchors parity (#3706)."""
import ast
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
WIDTH_COUNT = 241
TOP_WIDTHS = [('Assign', 110), ('BoolOp', 103), ('If', 91), ('Assign', 86), ('Call', 80)]
WIDTH_SHA256 = "b290872778b530be3783391d0c204c98a8ed91f22c0bc5e5072476664ed9b200"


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
