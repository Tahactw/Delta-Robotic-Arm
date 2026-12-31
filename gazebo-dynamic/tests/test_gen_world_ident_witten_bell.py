"""gen_world.py identifier witten-bell vs README.md anchors parity (#6228)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_WB = [4.639347013335, 4.053788148481, 0.157303370787]
CHAR_WB = [3.277854064825, 3.238867003577, 0.017051509769]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def witten_bell(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    p = [f / (n + v) for f in freq]
    unseen = v / (n + v)
    ent = sum(-x * math.log(x) for x in p)
    return [round(plugin, 12), round(ent, 12), round(unseen, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if witten_bell(vals) != IDENT_WB:
        errs.append("identifier witten-bell profile drifted; update pin deliberately")
    if witten_bell(list("".join(vals))) != CHAR_WB:
        errs.append("identifier character witten-bell profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzwb = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
