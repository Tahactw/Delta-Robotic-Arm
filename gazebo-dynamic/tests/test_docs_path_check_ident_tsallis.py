"""docs_path_check.py identifier tsallis vs DOCS_AUDIT.md anchors parity (#5147)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_TS = [10.213704533768, 1.63069737995, 0.961983471074, 0.498966942149]
CHAR_TS = [8.341544406768, 1.539368896597, 0.941304696923, 0.497769233543]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def tsallis(vals):
    c = Counter(vals)
    n = len(vals)
    p = [x / n for x in c.values()]
    return [round((1 - sum(q ** qq for q in p)) / (qq - 1), 12) for qq in (0.5, 1.5, 2, 3)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if tsallis(vals) != IDENT_TS:
        errs.append("identifier tsallis profile drifted; update pin deliberately")
    if tsallis(list("".join(vals))) != CHAR_TS:
        errs.append("identifier character tsallis profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzts = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
