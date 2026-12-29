"""gen_world.py identifier panzeri-treves vs README.md anchors parity (#5958)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_PT = [4.639347013335, 0.092777879124, 4.732124892459]
CHAR_PT = [3.277854064825, 0.008492963028, 3.286347027853]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def panzeri_treves(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    plugin = sum(-(f / n) * math.log(f / n) for f in freq)
    corr = (v - 1) / (2 * n) + (1 - sum((f / n) ** 2 for f in freq)) / (12 * n * n)
    return [round(plugin, 12), round(corr, 12), round(plugin + corr, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if panzeri_treves(vals) != IDENT_PT:
        errs.append("identifier panzeri-treves profile drifted; update pin deliberately")
    if panzeri_treves(list("".join(vals))) != CHAR_PT:
        errs.append("identifier character panzeri-treves profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzpt = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
