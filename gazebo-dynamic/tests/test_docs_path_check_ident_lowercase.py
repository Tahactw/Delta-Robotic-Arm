"""docs_path_check.py identifier lowercase vs DOCS_AUDIT.md anchors parity (#4066)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
LOWERCASE_HISTOGRAM = {0: 6, 1: 2, 2: 4, 3: 41, 4: 19, 5: 7, 6: 9, 7: 9, 8: 7, 10: 2, 12: 4}


def identifier_lowercase(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(sum(c.islower() for c in value))
    return out


def errors(script, doc):
    errs = []
    vals = identifier_lowercase(script)
    if len(vals) != IDENT_COUNT:
        errs.append(f"identifier count drifted: {len(vals)}")
    if dict(sorted(Counter(vals).items())) != LOWERCASE_HISTOGRAM:
        errs.append("identifier lowercase histogram drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nabcdef = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
