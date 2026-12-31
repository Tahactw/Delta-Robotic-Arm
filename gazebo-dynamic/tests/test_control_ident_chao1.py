"""control.py identifier chao1 vs CONTROL.md anchors parity (#5626)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_CHAO = [30, 41, 193.975609756098, 193.346387776294]
CHAR_CHAO = [3, 1, 50.5, 47.49970771629]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def chao1(vals):
    n = len(vals)
    freq = list(Counter(vals).values())
    v = len(freq)
    f1 = sum(1 for f in freq if f == 1)
    f2 = sum(1 for f in freq if f == 2)
    est = v + (f1 * f1 / (2 * f2) if f2 else f1 * (f1 - 1) / 2)
    bc = v + ((n - 1) / n) * (f1 * (f1 - 1) / (2 * (f2 + 1)))
    return [f1, f2, round(est, 12), round(bc, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if chao1(vals) != IDENT_CHAO:
        errs.append("identifier chao1 profile drifted; update pin deliberately")
    if chao1(list("".join(vals))) != CHAR_CHAO:
        errs.append("identifier character chao1 profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzchao = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
