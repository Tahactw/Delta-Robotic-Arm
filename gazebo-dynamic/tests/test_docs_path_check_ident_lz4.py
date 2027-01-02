"""docs_path_check.py identifier lz4 vs DOCS_AUDIT.md anchors parity (#7007)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_LZ4 = [6.0, 0, 110]
CHAR_LZ4 = [5.478743068392, 45, 269]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lz4(vals):
    n = len(vals)
    i = 0
    seqs = 0
    lits = 0
    bits = 0
    litbits = math.ceil(math.log2(len(set(vals))))
    while i < n:
        best = 0
        for j in range(max(0, i - 65535), i):
            length = 0
            while i + length < n and vals[j + length] == vals[i + length]:
                length += 1
            if length > best:
                best = length
        if best >= 4 and i + best < n:
            seqs += 1
            bits += 24 + litbits
            i += best
        else:
            lits += 1
            bits += litbits
            i += 1
    return [round(bits / n, 12), seqs, lits]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lz4(vals) != IDENT_LZ4:
        errs.append("identifier lz4 profile drifted; update pin deliberately")
    if lz4(list("".join(vals))) != CHAR_LZ4:
        errs.append("identifier character lz4 profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlz4 = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
