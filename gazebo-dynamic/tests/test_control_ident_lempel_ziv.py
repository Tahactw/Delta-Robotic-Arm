"""control.py identifier lempel-ziv vs CONTROL.md anchors parity (#6466)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_LZ = [522, 0.542056074766, 8.967562041323]
CHAR_LZ = [1468, 0.28604832424, 4.589129963107]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lempel_ziv(vals):
    seen = set()
    phrases = 0
    cur = ()
    for x in vals:
        cur = cur + (x,)
        if cur not in seen:
            seen.add(cur)
            phrases += 1
            cur = ()
    if cur:
        phrases += 1
    n = len(vals)
    v = len(set(vals))
    bits = phrases * (math.log2(max(phrases, 1)) + math.log2(max(v, 1)))
    return [phrases, round(phrases / n, 12), round(bits / n, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lempel_ziv(vals) != IDENT_LZ:
        errs.append("identifier lempel-ziv profile drifted; update pin deliberately")
    if lempel_ziv(list("".join(vals))) != CHAR_LZ:
        errs.append("identifier character lempel-ziv profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
