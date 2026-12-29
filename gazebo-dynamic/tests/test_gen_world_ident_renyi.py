"""gen_world.py identifier renyi vs README.md anchors parity (#5568)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_RENYI = [5.123963979403, 4.885823796847, 4.639347013335, 4.20548305516, 3.911385551866, 3.330783848169]
CHAR_RENYI = [3.871201010908, 3.504897735596, 3.277854064825, 3.055688093904, 2.946665157397, 2.679070818212]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def renyi(vals):
    n = len(vals)
    p = [f / n for f in Counter(vals).values()]

    def h(q):
        if q == 1:
            return -sum(x * math.log(x) for x in p)
        return math.log(sum(x ** q for x in p)) / (1 - q)

    return [round(h(q), 12) for q in (0, 0.5, 1, 2, 3, 10)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if renyi(vals) != IDENT_RENYI:
        errs.append("identifier renyi profile drifted; update pin deliberately")
    if renyi(list("".join(vals))) != CHAR_RENYI:
        errs.append("identifier character renyi profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzrenyi = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
