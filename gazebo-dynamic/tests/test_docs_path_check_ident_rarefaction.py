"""docs_path_check.py identifier rarefaction vs DOCS_AUDIT.md anchors parity (#5087)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_RARE = [9.578876702, 19.502914443, 30.698562445, 37.474153947]
CHAR_RARE = [20.667690199, 27.73536374, 32.436514813, 34.441376511]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def rarefaction(vals):
    c = list(Counter(vals).values())
    n = len(vals)
    out = []
    for frac in (0.1, 0.25, 0.5, 0.75):
        m = int(n * frac)
        out.append(round(sum(1 - math.comb(n - x, m) / math.comb(n, m) for x in c), 9))
    return out


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if rarefaction(vals) != IDENT_RARE:
        errs.append("identifier rarefaction profile drifted; update pin deliberately")
    if rarefaction(list("".join(vals))) != CHAR_RARE:
        errs.append("identifier character rarefaction profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzrare = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
