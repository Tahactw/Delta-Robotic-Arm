"""docs_path_check.py identifier initials vs DOCS_AUDIT.md anchors parity (#3886)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
INITIAL_HISTOGRAM = {'E': 2, 'G': 2, 'P': 5, 'T': 2, '_': 2, 'a': 10, 'b': 4, 'c': 7, 'd': 10, 'e': 8, 'f': 1, 'm': 7, 'o': 3, 'p': 4, 'r': 21, 's': 10, 't': 12}


def identifier_initials(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value[0])
    return out


def errors(script, doc):
    errs = []
    vals = identifier_initials(script)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if dict(sorted(Counter(vals).items())) != INITIAL_HISTOGRAM:
        errs.append("identifier initial histogram drifted; update pin")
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
