"""control.py identifier panzeri-treves vs CONTROL.md anchors parity (#5956)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_PT = [4.556356785266, 0.094496452466, 4.650853237731]
CHAR_PT = [3.038151710886, 0.004384258622, 3.042535969508]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def panzeri_treves(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    corr = (v - 1) / (2 * n) + (1 - sum((f / n) ** 2 for f in freq)) / (12 * n * n)
    return [round(plugin, 12), round(corr, 12), round(plugin + corr, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if panzeri_treves(vals) != IDENT_PT:
        errs.append("identifier panzeri-treves profile drifted; update pin deliberately")
    if panzeri_treves(list("".join(vals))) != CHAR_PT:
        errs.append("identifier character panzeri-treves profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzpt = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
