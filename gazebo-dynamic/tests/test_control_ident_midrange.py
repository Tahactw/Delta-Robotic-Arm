"""control.py identifier midrange vs CONTROL.md anchors parity (#4936)."""
import ast
import statistics
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_MID = [1, 154, 77.5, 4.0, 3.5]
CHAR_MID = [1, 626, 313.5, 96.625, 68.5625]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def midrange(vals):
    x = sorted(Counter(vals).values())
    q = statistics.quantiles(x, n=4, method="inclusive")
    return [
        x[0],
        x[-1],
        round((x[0] + x[-1]) / 2, 12),
        round((q[0] + q[2]) / 2, 12),
        round((q[0] + 2 * statistics.median(x) + q[2]) / 4, 12),
    ]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if midrange(vals) != IDENT_MID:
        errs.append("identifier midrange profile drifted; update pin deliberately")
    if midrange(list("".join(vals))) != CHAR_MID:
        errs.append("identifier character midrange profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzmid = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
