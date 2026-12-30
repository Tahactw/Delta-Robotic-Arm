"""docs_path_check.py identifier theil vs DOCS_AUDIT.md anchors parity (#4637)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_THEIL = [0.240806129095, 0.230450850997]
CHAR_THEIL = [0.474637958735, 0.584535751764]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def theil(vals):
    x = list(Counter(vals).values())
    n = len(x)
    mu = sum(x) / n
    t = sum((v / mu) * math.log(v / mu) for v in x) / n
    l = sum(math.log(mu / v) for v in x) / n
    return [round(t, 12), round(l, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if theil(vals) != IDENT_THEIL:
        errs.append("identifier theil indices drifted; update pin deliberately")
    if theil(list("".join(vals))) != CHAR_THEIL:
        errs.append("identifier character theil indices drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzztheil = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
