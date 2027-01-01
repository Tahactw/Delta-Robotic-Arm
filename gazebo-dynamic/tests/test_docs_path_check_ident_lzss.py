"""docs_path_check.py identifier lzss vs DOCS_AUDIT.md anchors parity (#6887)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_LZSS = [6.963636363636, 108, 1]
CHAR_LZSS = [4.731977818854, 260, 74]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lzss(vals):
    window = 4096
    lit = math.ceil(math.log2(len(set(vals))))
    n = len(vals)
    i = 0
    bits = 0
    matches = 0
    tokens = 0
    while i < n:
        best = 0
        for j in range(max(0, i - window), i):
            length = 0
            while i + length < n and vals[j + length] == vals[i + length] and length < 18:
                length += 1
            if length > best:
                best = length
        tokens += 1
        if best >= 3:
            matches += 1
            bits += 17
            i += best
        else:
            bits += 1 + lit
            i += 1
    return [round(bits / n, 12), tokens, matches]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lzss(vals) != IDENT_LZSS:
        errs.append("identifier lzss profile drifted; update pin deliberately")
    if lzss(list("".join(vals))) != CHAR_LZSS:
        errs.append("identifier character lzss profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlzss = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
