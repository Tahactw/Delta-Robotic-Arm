"""control.py identifier chao-lee vs CONTROL.md anchors parity (#5836)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_CL = [30, 0.968847352025, 4.945003375872, 342.004445368627]
CHAR_CL = [3, 0.99941543258, 1.801394495605, 51.434250273804]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def chao_lee(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    f1 = sum(1 for f in freq if f == 1)
    c = 1 - f1 / n
    gamma2 = max(v / c * sum(f * (f - 1) for f in freq) / (n * (n - 1)) - 1, 0)
    est = v / c + n * (1 - c) / c * gamma2
    return [f1, round(c, 12), round(gamma2, 12), round(est, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if chao_lee(vals) != IDENT_CL:
        errs.append("identifier chao-lee profile drifted; update pin deliberately")
    if chao_lee(list("".join(vals))) != CHAR_CL:
        errs.append("identifier character chao-lee profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzcl = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
