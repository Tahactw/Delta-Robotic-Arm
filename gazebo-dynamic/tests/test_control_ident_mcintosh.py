"""control.py identifier mcintosh vs CONTROL.md anchors parity (#5596)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_MC = [173.554026170527, 0.885214704494, 0.180222249398]
CHAR_MC = [1268.001577286085, 0.883133453719, 0.247077470243]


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
        self.assertTrue(errors(self.s + "\nzzmc = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
