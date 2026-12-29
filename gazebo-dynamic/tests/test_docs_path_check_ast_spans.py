"""docs_path_check.py AST line spans vs DOCS_AUDIT.md anchors parity (#3646)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SPAN_COUNT = 241
TOP_SPANS = [('FunctionDef', 10), ('FunctionDef', 9), ('FunctionDef', 7), ('Expr', 6), ('Constant', 6)]
SPAN_HISTOGRAM = {1: 231, 2: 2, 3: 1, 4: 1, 5: 1, 6: 2, 7: 1, 9: 1, 10: 1}


def line_spans(script):
    return [(type(node).__name__, node.end_lineno - node.lineno + 1)
            for node in ast.walk(ast.parse(script))
            if hasattr(node, "lineno")]


def errors(script, doc):
    errs = []
    vals = line_spans(script)
    if len(vals) != SPAN_COUNT:
        errs.append(f"AST span count drifted: {len(vals)}")
    if sorted(vals, key=lambda x: -x[1])[:5] != TOP_SPANS:
        errs.append("AST top line spans drifted; update pin deliberately")
    if dict(sorted(Counter(s for _, s in vals).items())) != SPAN_HISTOGRAM:
        errs.append("AST span histogram drifted; update pin deliberately")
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
