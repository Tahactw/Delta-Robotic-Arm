"""gen_world.py identifier mcintosh vs README.md anchors parity (#5598)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_MC = [109.909053312273, 0.951270979047, 0.122121170347]
CHAR_MC = [600.447333244141, 0.915076972439, 0.217003011653]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def mcintosh(vals):
    n = len(vals)
    freq = list(Counter(vals).values())
    u = math.sqrt(sum(f * f for f in freq))
    e = (n - u) / (n - n / math.sqrt(len(freq)))
    return [round(u, 12), round(e, 12), round(u / n, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if mcintosh(vals) != IDENT_MC:
        errs.append("identifier mcintosh profile drifted; update pin deliberately")
    if mcintosh(list("".join(vals))) != CHAR_MC:
        errs.append("identifier character mcintosh profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzmc = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
