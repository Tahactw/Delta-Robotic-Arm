"""gen_world.py identifier rarefaction vs README.md anchors parity (#5088)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_RARE = [58.424144011, 101.604116782, 138.186192594, 157.358929801]
CHAR_RARE = [36.36677337, 43.178197229, 46.505474517, 47.588699683]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def rarefaction(vals):
    c = list(Counter(vals).values())
    n = len(vals)
    out = []
    for frac in (0.1, 0.25, 0.5, 0.75):
        m = int(n * frac)
        out.append(round(sum(1 - math.comb(n - x, m) / math.comb(n, m) for x in c), 9))
    return out


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if rarefaction(vals) != IDENT_RARE:
        errs.append("identifier rarefaction profile drifted; update pin deliberately")
    if rarefaction(list("".join(vals))) != CHAR_RARE:
        errs.append("identifier character rarefaction profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzrare = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
