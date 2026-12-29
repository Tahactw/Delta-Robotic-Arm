"""docs_path_check.py identifier lengths vs DOCS_AUDIT.md anchors parity (#3796)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
TOP_IDENTS = [('id', 'extract_paths', 13), ('name', 'extract_paths', 13), ('id', 'missing_paths', 13), ('name', 'missing_paths', 13), ('attr', 'startswith', 10)]
LENGTH_HISTOGRAM = {1: 2, 2: 4, 3: 38, 4: 22, 5: 9, 6: 9, 7: 9, 8: 4, 9: 7, 10: 2, 13: 4}


def identifier_lengths(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append((field, value, len(value)))
    return out


def errors(script, doc):
    errs = []
    vals = identifier_lengths(script)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if sorted(vals, key=lambda x: (-x[2], x[1], x[0]))[:5] != TOP_IDENTS:
        errs.append("top identifier lengths drifted; update pin deliberately")
    if dict(sorted(Counter(x[2] for x in vals).items())) != LENGTH_HISTOGRAM:
        errs.append("identifier length histogram drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nlonger_identifier_name = 1\n",
                               self.d))


if __name__ == "__main__":
    unittest.main()
