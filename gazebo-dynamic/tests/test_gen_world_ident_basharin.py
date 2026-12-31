"""gen_world.py identifier basharin vs README.md anchors parity (#6018)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_BASH = [4.639347013335, 0.001184321438, 0.034413971557]
CHAR_BASH = [3.277854064825, 0.000251548866, 0.015860292105]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def basharin(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    var = (sum((f / n) * (math.log(f / n) ** 2) for f in freq) - plugin ** 2 + (v - 1) / (2 * n)) / n
    return [round(plugin, 12), round(var, 12), round(math.sqrt(var), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if basharin(vals) != IDENT_BASH:
        errs.append("identifier basharin profile drifted; update pin deliberately")
    if basharin(list("".join(vals))) != CHAR_BASH:
        errs.append("identifier character basharin profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzbash = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
