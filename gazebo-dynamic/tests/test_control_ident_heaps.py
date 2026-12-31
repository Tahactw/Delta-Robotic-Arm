"""control.py identifier heaps vs CONTROL.md anchors parity (#5326)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_HEAPS = [[(10, 10), (50, 39), (100, 70), (250, 142), (500, 167), (963, 183)], 0.636435954658, 2.309745051562]
CHAR_HEAPS = [[(10, 7), (50, 20), (100, 25), (250, 39), (500, 41), (5132, 46)], 0.301687569601, 3.494704590148]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def heaps(vals):
    seen = set()
    pts = []
    for i, v in enumerate(vals, 1):
        seen.add(v)
        if i in (10, 50, 100, 250, 500, len(vals)):
            pts.append((i, len(seen)))
    x1, y1 = pts[0]
    x2, y2 = pts[-1]
    beta = (math.log(y2) - math.log(y1)) / (math.log(x2) - math.log(x1))
    return [pts, round(beta, 12), round(y2 / (x2 ** beta), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if heaps(vals) != IDENT_HEAPS:
        errs.append("identifier heaps profile drifted; update pin deliberately")
    if heaps(list("".join(vals))) != CHAR_HEAPS:
        errs.append("identifier character heaps profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzheaps = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
