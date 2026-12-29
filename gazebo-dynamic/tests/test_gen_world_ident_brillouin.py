"""gen_world.py identifier brillouin vs README.md anchors parity (#5508)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_BRILL = [4.352148164523, 4.639347013335, -0.287198848812]
CHAR_BRILL = [3.23590642156, 3.277854064825, -0.041947643265]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def brillouin(vals):
    n = len(vals)
    freq = list(Counter(vals).values())
    hb = (math.lgamma(n + 1) - sum(math.lgamma(f + 1) for f in freq)) / n
    p = [f / n for f in freq]
    h = -sum(x * math.log(x) for x in p)
    return [round(hb, 12), round(h, 12), round(hb - h, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if brillouin(vals) != IDENT_BRILL:
        errs.append("identifier brillouin profile drifted; update pin deliberately")
    if brillouin(list("".join(vals))) != CHAR_BRILL:
        errs.append("identifier character brillouin profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzbrill = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
