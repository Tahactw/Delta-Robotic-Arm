"""control.py identifier jelinek-mercer vs CONTROL.md anchors parity (#6286)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_JM = [4.556356785266, 4.757858650032, 4.996692113909]
CHAR_JM = [3.038151710886, 3.3512409982, 3.640203535581]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def jelinek_mercer(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)

    def ent(lam):
        p = [lam * f / n + (1 - lam) / v for f in freq]
        return sum(-x * math.log(x) for x in p)

    return [round(plugin, 12), round(ent(0.8), 12), round(ent(0.5), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if jelinek_mercer(vals) != IDENT_JM:
        errs.append("identifier jelinek-mercer profile drifted; update pin deliberately")
    if jelinek_mercer(list("".join(vals))) != CHAR_JM:
        errs.append("identifier character jelinek-mercer profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzjm = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
