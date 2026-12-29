"""config_check.py AST line spans vs CONTROL.md anchors parity (#3648)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SPAN_COUNT = 1220
TOP_SPANS = [('FunctionDef', 82), ('FunctionDef', 37), ('FunctionDef', 35), ('FunctionDef', 27), ('Expr', 16)]
SPAN_HISTOGRAM = {1: 1103, 2: 50, 3: 20, 4: 5, 5: 6, 6: 16, 8: 7, 9: 1, 10: 2, 12: 2, 13: 2, 16: 2, 27: 1, 35: 1, 37: 1, 82: 1}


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
