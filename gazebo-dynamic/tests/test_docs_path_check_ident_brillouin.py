"""docs_path_check.py identifier brillouin vs DOCS_AUDIT.md anchors parity (#5507)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_BRILL = [3.017822628898, 3.496863489189, -0.479040860291]
CHAR_BRILL = [2.958032628297, 3.080710102754, -0.122677474457]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def brillouin(vals):
    n = len(vals)
    freq = list(Counter(vals).values())
    hb = (math.lgamma(n + 1) - sum(math.lgamma(f + 1) for f in freq)) / n
    p = [f / n for f in freq]
    h = -sum(x * math.log(x) for x in p)
    return [round(hb, 12), round(h, 12), round(hb - h, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if brillouin(vals) != IDENT_BRILL:
        errs.append("identifier brillouin profile drifted; update pin deliberately")
    if brillouin(list("".join(vals))) != CHAR_BRILL:
        errs.append("identifier character brillouin profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzbrill = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
