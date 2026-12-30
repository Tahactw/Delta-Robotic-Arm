"""gen_world.py identifier wolpert-wolf vs README.md anchors parity (#6108)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_WW = [4.639347013335, 4.553862018238, 4.698917066576]
CHAR_WW = [3.277854064825, 3.270051421092, 3.293881470223]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def psi(x):
    r = 0
    while x < 10:
        r -= 1 / x
        x += 1
    return r + math.log(x) - 1 / (2 * x) - 1 / (12 * x * x) + 1 / (120 * x ** 4)


def wolpert_wolf(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)

    def post(a):
        total = n + v * a
        return psi(total + 1) - sum(((f + a) / total) * psi(f + a + 1) for f in freq)

    return [round(plugin, 12), round(post(1 / v), 12), round(post(1), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if wolpert_wolf(vals) != IDENT_WW:
        errs.append("identifier wolpert-wolf profile drifted; update pin deliberately")
    if wolpert_wolf(list("".join(vals))) != CHAR_WW:
        errs.append("identifier character wolpert-wolf profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzww = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
