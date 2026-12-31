"""gen_world.py identifier lz77 vs README.md anchors parity (#6828)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_LZ77 = [720, 0.8, 62]
CHAR_LZ77 = [1650, 0.596313697145, 246]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lz77(vals):
    window = 256
    n = len(vals)
    i = 0
    tokens = 0
    matches = 0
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
            i += best
        else:
            i += 1
    return [tokens, round(tokens / n, 12), matches]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lz77(vals) != IDENT_LZ77:
        errs.append("identifier lz77 profile drifted; update pin deliberately")
    if lz77(list("".join(vals))) != CHAR_LZ77:
        errs.append("identifier character lz77 profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlz77 = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
