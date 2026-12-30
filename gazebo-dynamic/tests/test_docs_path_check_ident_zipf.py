"""docs_path_check.py identifier zipf vs DOCS_AUDIT.md anchors parity (#4517)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_ZIPF_SLOPE = -0.717268423606
IDENT_TOP_FREQ = 10
CHAR_ZIPF_SLOPE = -1.22024749662
CHAR_TOP_FREQ = 57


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
    if "docs_path_check" in doc:
        errs.append("DOCS_AUDIT.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/docs_path_check.py").read_text()
        self.d = (GD / "DOCS_AUDIT.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzzipf = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
