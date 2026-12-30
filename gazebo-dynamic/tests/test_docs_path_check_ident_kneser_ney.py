"""docs_path_check.py identifier kneser-ney vs DOCS_AUDIT.md anchors parity (#6257)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_KN = [3.496863489189, 3.425538535176, 0.286363636364]
CHAR_KN = [3.080710102754, 3.049844403276, 0.048521256932]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def kneser_ney(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    discount = 0.75
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    lam = discount * v / n
    cont = [math.sqrt(f) for f in freq]
    total = sum(cont)
    p = [max(f - discount, 0) / n + lam * c / total for f, c in zip(freq, cont)]
    ent = sum(-x * math.log(x) for x in p)
    return [round(plugin, 12), round(ent, 12), round(lam, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if kneser_ney(vals) != IDENT_KN:
        errs.append("identifier kneser-ney profile drifted; update pin deliberately")
    if kneser_ney(list("".join(vals))) != CHAR_KN:
        errs.append("identifier character kneser-ney profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzkn = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
