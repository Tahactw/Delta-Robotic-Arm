"""docs_path_check.py identifier lmoment vs DOCS_AUDIT.md anchors parity (#4907)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_LM = [2.619047619048, 0.998838559814, 0.470363017584, 0.273708894207]
CHAR_LM = [15.457142857143, 8.468907563025, 0.418967348797, 0.167057505093]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lmoments(vals):
    x = sorted(Counter(vals).values())
    n = len(x)
    b = [
        sum(x[i] * (i / (n - 1)) ** r for i in range(n)) / n if r else sum(x) / n
        for r in range(4)
    ]
    l1 = b[0]
    l2 = 2 * b[1] - b[0]
    l3 = 6 * b[2] - 6 * b[1] + b[0]
    l4 = 20 * b[3] - 30 * b[2] + 12 * b[1] - b[0]
    return [round(l1, 12), round(l2, 12), round(l3 / l2, 12), round(l4 / l2, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lmoments(vals) != IDENT_LM:
        errs.append("identifier lmoment profile drifted; update pin deliberately")
    if lmoments(list("".join(vals))) != CHAR_LM:
        errs.append("identifier character lmoment profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlm = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
