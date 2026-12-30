"""docs_path_check.py identifier winsorized vs DOCS_AUDIT.md anchors parity (#4817)."""
import ast
import statistics
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_WINS = [1, 7, 2.52380952381, 3.011337868481]
CHAR_WINS = [2, 50, 15.257142857143, 236.648163265306]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def winsorized(vals):
    x = sorted(Counter(vals).values())
    n = len(x)
    k = max(1, int(n * 0.05))
    lo, hi = x[k], x[-k - 1]
    w = [min(max(v, lo), hi) for v in x]
    return [lo, hi, round(sum(w) / n, 12), round(statistics.pvariance(w), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if winsorized(vals) != IDENT_WINS:
        errs.append("identifier winsorized profile drifted; update pin deliberately")
    if winsorized(list("".join(vals))) != CHAR_WINS:
        errs.append("identifier character winsorized profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzwins = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
