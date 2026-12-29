"""gen_world.py identifier chao-shen vs README.md anchors parity (#5868)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_CS = [30, 0.966666666667, 4.89281853029, 4.639347013335]
CHAR_CS = [1, 0.999638597759, 3.282543711343, 3.277854064825]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def chao_shen(vals):
    freq = list(Counter(vals).values())
    n = len(vals)
    f1 = sum(1 for f in freq if f == 1)
    c = 1 - f1 / n
    h = sum(-(f / n) * math.log(f / n) / (1 - (1 - f / n) ** n) for f in freq)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    return [f1, round(c, 12), round(h, 12), round(plugin, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if chao_shen(vals) != IDENT_CS:
        errs.append("identifier chao-shen profile drifted; update pin deliberately")
    if chao_shen(list("".join(vals))) != CHAR_CS:
        errs.append("identifier character chao-shen profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzcs = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
