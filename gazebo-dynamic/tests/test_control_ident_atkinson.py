"""control.py identifier atkinson vs CONTROL.md anchors parity (#4606)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_ATKINSON = [0.23227622147, 0.36452752508]
CHAR_ATKINSON = [0.408726759433, 0.745865397881]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def atkinson(vals, eps):
    x = list(Counter(vals).values())
    n = len(x)
    mu = sum(x) / n
    if eps == 1:
        ede = math.exp(sum(math.log(v) for v in x) / n)
    else:
        ede = (sum(v ** (1 - eps) for v in x) / n) ** (1 / (1 - eps))
    return round(1 - ede / mu, 12)


def indices(vals):
    return [atkinson(vals, eps) for eps in (0.5, 1.0)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if indices(vals) != IDENT_ATKINSON:
        errs.append("identifier atkinson indices drifted; update pin deliberately")
    if indices(list("".join(vals))) != CHAR_ATKINSON:
        errs.append("identifier character atkinson indices drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzatk = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
