"""docs_path_check.py identifier hill vs DOCS_AUDIT.md anchors parity (#5117)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_HILL = [42, 33.011747705379, 26.304347826087, 0.785993992985, 0.626293995859]
CHAR_HILL = [35, 21.77385858476, 17.03713836661, 0.622110245279, 0.486775381903]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def hill(vals):
    c = Counter(vals)
    n = len(vals)
    p = [x / n for x in c.values()]
    q0 = len(c)
    q1 = math.exp(-sum(q * math.log(q) for q in p))
    q2 = 1 / sum(q * q for q in p)
    return [q0, round(q1, 12), round(q2, 12), round(q1 / q0, 12), round(q2 / q0, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if hill(vals) != IDENT_HILL:
        errs.append("identifier hill profile drifted; update pin deliberately")
    if hill(list("".join(vals))) != CHAR_HILL:
        errs.append("identifier character hill profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzhill = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
