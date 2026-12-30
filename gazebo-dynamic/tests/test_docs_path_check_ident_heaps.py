"""docs_path_check.py identifier heaps vs DOCS_AUDIT.md anchors parity (#5327)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_HEAPS = [[(10, 10), (50, 30), (100, 40), (110, 42)], 0.598476731477, 2.52071223012]
CHAR_HEAPS = [[(10, 8), (50, 23), (100, 31), (250, 34), (500, 35), (541, 35)], 0.369824064613, 3.414018910535]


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
        self.assertTrue(errors(self.s + "\nzzheaps = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
