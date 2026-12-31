"""control.py identifier kneser-ney vs CONTROL.md anchors parity (#6256)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_KN = [4.556356785266, 4.495078457105, 0.142523364486]
CHAR_KN = [3.038151710886, 3.027579521734, 0.006722525331]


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
    if "control" not in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/control.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzkn = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
