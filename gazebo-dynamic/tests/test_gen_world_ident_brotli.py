"""gen_world.py identifier brotli vs README.md anchors parity (#6948)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_BROTLI = [5.867282717092, 760, 35]
CHAR_BROTLI = [2.405620475382, 1249, 250]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def brotli(vals):
    window = 4096
    n = len(vals)
    i = 0
    toks = []
    while i < n:
        best = 0
        for j in range(max(0, i - window), i):
            length = 0
            while i + length < n and vals[j + length] == vals[i + length] and length < 24:
                length += 1
            if length > best:
                best = length
        if best >= 4:
            toks.append(("M", best))
            i += best
        else:
            toks.append(("L", vals[i]))
            i += 1
    v = len(set(vals))
    ctx = {}
    bits = 0
    prev = None
    for t in toks:
        if t[0] == "L":
            c = ctx.setdefault(prev, Counter())
            total = sum(c.values())
            bits += -math.log2((c[t[1]] + 0.5) / (total + 0.5 * v))
            c[t[1]] += 1
            prev = t[1]
        else:
            bits += 4 + math.log2(t[1])
            prev = None
    return [round(bits / n, 12), len(toks), sum(1 for t in toks if t[0] == "M")]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if brotli(vals) != IDENT_BROTLI:
        errs.append("identifier brotli profile drifted; update pin deliberately")
    if brotli(list("".join(vals))) != CHAR_BROTLI:
        errs.append("identifier character brotli profile drifted; update pin")
    if "gen_world" in doc:
        errs.append("README.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/gen_world.py").read_text()
        self.d = (GD / "README.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzbrotli = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
