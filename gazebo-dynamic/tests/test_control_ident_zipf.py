"""control.py identifier zipf vs CONTROL.md anchors parity (#4516)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_ZIPF_SLOPE = -0.816295960808
IDENT_TOP_FREQ = 154
CHAR_ZIPF_SLOPE = -1.976528752564
CHAR_TOP_FREQ = 626


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def zipf(vals):
    freq = sorted(Counter(vals).values(), reverse=True)
    xs = [math.log(i + 1) for i in range(len(freq))]
    ys = [math.log(v) for v in freq]
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return round(slope, 12), freq[0]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if zipf(vals) != (IDENT_ZIPF_SLOPE, IDENT_TOP_FREQ):
        errs.append("identifier zipf drifted; update pin deliberately")
    if zipf(list("".join(vals))) != (CHAR_ZIPF_SLOPE, CHAR_TOP_FREQ):
        errs.append("identifier character zipf drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzzipf = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
