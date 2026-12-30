"""docs_path_check.py identifier lzx vs DOCS_AUDIT.md anchors parity (#7247)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_LZX = [13.781818181818, 1, 107]
CHAR_LZX = [7.375231053604, 74, 186]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lzx(vals):
    n = len(vals)
    i = 0
    copies = 0
    lits = 0
    bits = 0
    litbits = math.ceil(math.log2(len(set(vals))))
    while i < n:
        best = 0
        for j in range(max(0, i - 65536), i):
            length = 0
            while i + length < n and vals[j + length] == vals[i + length]:
                length += 1
            if length > best:
                best = length
        if best >= 3:
            copies += 1
            bits += 16 + math.ceil(math.log2(best + 1))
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
    if lzx(vals) != IDENT_LZX:
        errs.append("identifier lzx profile drifted; update pin deliberately")
    if lzx(list("".join(vals))) != CHAR_LZX:
        errs.append("identifier character lzx profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlzx = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
