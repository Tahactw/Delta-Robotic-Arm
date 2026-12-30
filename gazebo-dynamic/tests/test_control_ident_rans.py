"""control.py identifier rans vs CONTROL.md anchors parity (#6646)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_RANS = [6.573891973513, 0, 0.005131770022]
CHAR_RANS = [4.383263303328, 3, 0.000136056545]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def rans(vals):
    m = 4096
    counts = Counter(vals)
    n = len(vals)
    q = {x: max(1, round(counts[x] / n * m)) for x in counts}
    while sum(q.values()) > m:
        x = max(q, key=lambda k: q[k])
        q[x] -= 1
    while sum(q.values()) < m:
        x = max(counts, key=lambda k: counts[k] / n * m - q[k])
        q[x] += 1
    bits = sum(-math.log2(q[x] / m) for x in vals)
    return [
        round(bits / n, 12),
        sum(1 for x in q.values() if x == 1),
        round(max(abs(q[x] / m - counts[x] / n) for x in q), 12),
    ]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if rans(vals) != IDENT_RANS:
        errs.append("identifier rans profile drifted; update pin deliberately")
    if rans(list("".join(vals))) != CHAR_RANS:
        errs.append("identifier character rans profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzrans = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
