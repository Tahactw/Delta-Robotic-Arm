"""gen_world.py identifier heaps vs README.md anchors parity (#5328)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_HEAPS = [[(10, 10), (50, 42), (100, 67), (250, 117), (500, 150), (900, 168)], 0.626999605119, 2.360480379438]
CHAR_HEAPS = [[(10, 8), (50, 23), (100, 35), (250, 42), (500, 43), (2767, 48)], 0.318652060526, 3.840943568047]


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
    if "gen_world" in doc:
        errs.append("README.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/gen_world.py").read_text()
        self.d = (GD / "README.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzheaps = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
