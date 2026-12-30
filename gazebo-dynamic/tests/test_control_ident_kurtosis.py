"""control.py identifier kurtosis vs CONTROL.md anchors parity (#4756)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_KURT = [139.797550570603, 143.727206062257, 142.797550570603]
CHAR_KURT = [1.773617937397, 2.125371002957, 4.773617937397]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def kurtosis(vals):
    x = list(Counter(vals).values())
    n = len(x)
    mu = sum(x) / n
    m2 = sum((v - mu) ** 2 for v in x) / n
    m4 = sum((v - mu) ** 4 for v in x) / n
    g2 = m4 / m2 ** 2 - 3
    adj = ((n - 1) / ((n - 2) * (n - 3))) * ((n + 1) * g2 + 6)
    return [round(g2, 12), round(adj, 12), round(m4 / m2 ** 2, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if kurtosis(vals) != IDENT_KURT:
        errs.append("identifier kurtosis profile drifted; update pin deliberately")
    if kurtosis(list("".join(vals))) != CHAR_KURT:
        errs.append("identifier character kurtosis profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzkurt = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
