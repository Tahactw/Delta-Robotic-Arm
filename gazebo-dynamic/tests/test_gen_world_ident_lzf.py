"""gen_world.py identifier lzf vs README.md anchors parity (#7128)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_LZF = [12.257777777778, 72, 617]
CHAR_LZF = [5.770148174919, 353, 701]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lzf(vals):
    n = len(vals)
    i = 0
    copies = 0
    lits = 0
    bits = 0
    litbits = math.ceil(math.log2(len(set(vals))))
    while i < n:
        best = 0
        for j in range(max(0, i - 8192), i):
            length = 0
            while i + length < n and vals[j + length] == vals[i + length] and length < 264:
                length += 1
            if length > best:
                best = length
        if best >= 3:
            copies += 1
            bits += 16 if best <= 8 else 24
            i += best
        else:
            lits += 1
            bits += 8 + litbits
            i += 1
    return [round(bits / n, 12), copies, lits]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lzf(vals) != IDENT_LZF:
        errs.append("identifier lzf profile drifted; update pin deliberately")
    if lzf(list("".join(vals))) != CHAR_LZF:
        errs.append("identifier character lzf profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlzf = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
