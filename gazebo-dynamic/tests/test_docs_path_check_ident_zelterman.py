"""docs_path_check.py identifier zelterman vs DOCS_AUDIT.md anchors parity (#5717)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_ZELT = [14, 14, 2.0, 48.573740995486]
CHAR_ZELT = [0, 8, 0, 35]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def zelterman(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    f1 = sum(1 for f in freq if f == 1)
    f2 = sum(1 for f in freq if f == 2)
    lam = 2 * f2 / f1 if f1 else 0
    est = v / (1 - math.exp(-lam)) if lam else v
    return [f1, f2, round(lam, 12), round(est, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if zelterman(vals) != IDENT_ZELT:
        errs.append("identifier zelterman profile drifted; update pin deliberately")
    if zelterman(list("".join(vals))) != CHAR_ZELT:
        errs.append("identifier character zelterman profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzzelt = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
