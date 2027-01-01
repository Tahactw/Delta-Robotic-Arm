"""gen_world.py identifier lzjb vs README.md anchors parity (#7158)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_LZJB = [7.53, 72, 617]
CHAR_LZJB = [4.186844958439, 343, 822]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lzjb(vals):
    n = len(vals)
    i = 0
    copies = 0
    lits = 0
    bits = 0
    litbits = math.ceil(math.log2(len(set(vals))))
    while i < n:
        best = 0
        for j in range(max(0, i - 1023), i):
            length = 0
            while i + length < n and vals[j + length] == vals[i + length] and length < 18:
                length += 1
            if length > best:
                best = length
        if best >= 3:
            copies += 1
            bits += 17
            i += best
        else:
            lits += 1
            bits += 1 + litbits
            i += 1
    return [round(bits / n, 12), copies, lits]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lzjb(vals) != IDENT_LZJB:
        errs.append("identifier lzjb profile drifted; update pin deliberately")
    if lzjb(list("".join(vals))) != CHAR_LZJB:
        errs.append("identifier character lzjb profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlzjb = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
