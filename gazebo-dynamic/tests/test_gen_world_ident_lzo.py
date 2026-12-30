"""gen_world.py identifier lzo vs README.md anchors parity (#7068)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_LZO = [7.452222222222, 72, 617]
CHAR_LZO = [3.913986266715, 353, 701]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lzo(vals):
    n = len(vals)
    i = 0
    copies = 0
    lits = 0
    bits = 0
    litbits = math.ceil(math.log2(len(set(vals))))
    while i < n:
        best = 0
        for j in range(max(0, i - 49151), i):
            length = 0
            while i + length < n and vals[j + length] == vals[i + length]:
                length += 1
            if length > best:
                best = length
        if best >= 3:
            copies += 1
            bits += 16 + max(0, best - 8)
            i += best
        else:
            lits += 1
            bits += litbits + 1
            i += 1
    return [round(bits / n, 12), copies, lits]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lzo(vals) != IDENT_LZO:
        errs.append("identifier lzo profile drifted; update pin deliberately")
    if lzo(list("".join(vals))) != CHAR_LZO:
        errs.append("identifier character lzo profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlzo = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
