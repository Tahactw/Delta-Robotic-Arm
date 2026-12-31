"""control.py identifier arithmetic-coding vs CONTROL.md anchors parity (#6436)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_ARITH = [6.573433338624, 6.947098731117, 0.373665392494]
CHAR_ARITH = [4.383126406764, 4.419412839801, 0.036286433038]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def arithmetic_coding(vals):
    freq = Counter(vals)
    n = len(vals)
    v = len(freq)
    ideal = sum(-f * math.log2(f / n) for f in freq.values())
    counts = Counter()
    adapt = 0
    for i, x in enumerate(vals):
        p = (counts[x] + 0.5) / (i + 0.5 * v)
        adapt += -math.log2(p)
        counts[x] += 1
    return [round(ideal / n, 12), round(adapt / n, 12), round((adapt - ideal) / n, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if arithmetic_coding(vals) != IDENT_ARITH:
        errs.append("identifier arithmetic-coding profile drifted; update pin deliberately")
    if arithmetic_coding(list("".join(vals))) != CHAR_ARITH:
        errs.append("identifier character arithmetic-coding profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzarith = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
