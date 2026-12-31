"""control.py identifier miller-madow vs CONTROL.md anchors parity (#5926)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_MM = [4.556356785266, 0.094496365524, 4.65085315079]
CHAR_MM = [3.038151710886, 0.004384255651, 3.042535966537]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def miller_madow(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    corr = (v - 1) / (2 * n)
    return [round(plugin, 12), round(corr, 12), round(plugin + corr, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if miller_madow(vals) != IDENT_MM:
        errs.append("identifier miller-madow profile drifted; update pin deliberately")
    if miller_madow(list("".join(vals))) != CHAR_MM:
        errs.append("identifier character miller-madow profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzmm = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
