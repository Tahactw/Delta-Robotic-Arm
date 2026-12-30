"""gen_world.py identifier theil vs README.md anchors parity (#4638)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_THEIL = [0.484616966069, 0.455678342242]
CHAR_THEIL = [0.593346946083, 0.871232301213]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def theil(vals):
    x = list(Counter(vals).values())
    n = len(x)
    mu = sum(x) / n
    t = sum((v / mu) * math.log(v / mu) for v in x) / n
    l = sum(math.log(mu / v) for v in x) / n
    return [round(t, 12), round(l, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if theil(vals) != IDENT_THEIL:
        errs.append("identifier theil indices drifted; update pin deliberately")
    if theil(list("".join(vals))) != CHAR_THEIL:
        errs.append("identifier character theil indices drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzztheil = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
