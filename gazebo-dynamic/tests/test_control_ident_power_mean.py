"""control.py identifier power-mean vs CONTROL.md anchors parity (#4876)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_PM = [1.997514898993, 2.490842898714, 3.344043679496, 5.262295081967, 12.829482780506, 27.319178546881]
CHAR_PM = [3.295656095995, 6.217163942743, 28.35258213207, 111.565217391304, 186.956632962555, 242.00398813893]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def power_means(vals):
    x = list(Counter(vals).values())
    n = len(x)
    out = []
    for p in (-2, -1, 0, 1, 2, 3):
        if p == 0:
            out.append(round(math.exp(sum(math.log(v) for v in x) / n), 12))
        else:
            out.append(round((sum(v ** p for v in x) / n) ** (1 / p), 12))
    return out


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if power_means(vals) != IDENT_PM:
        errs.append("identifier power-mean profile drifted; update pin deliberately")
    if power_means(list("".join(vals))) != CHAR_PM:
        errs.append("identifier character power-mean profile drifted; update pin")
    if "control" not in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/control.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzpm = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
