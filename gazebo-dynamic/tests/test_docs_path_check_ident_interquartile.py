"""docs_path_check.py identifier interquartile vs DOCS_AUDIT.md anchors parity (#4697)."""
import ast
import statistics
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_IQR = [1.0, 2.0, 3.0, 2.0]
CHAR_IQR = [3.0, 10.0, 21.5, 18.5]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def iqr(vals):
    freq = sorted(Counter(vals).values())
    q = statistics.quantiles(freq, n=4, method="inclusive")
    return [round(q[0], 12), round(q[1], 12), round(q[2], 12), round(q[2] - q[0], 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if iqr(vals) != IDENT_IQR:
        errs.append("identifier interquartile profile drifted; update pin deliberately")
    if iqr(list("".join(vals))) != CHAR_IQR:
        errs.append("identifier character interquartile profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzziqr = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
