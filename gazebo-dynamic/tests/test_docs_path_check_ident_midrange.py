"""docs_path_check.py identifier midrange vs DOCS_AUDIT.md anchors parity (#4937)."""
import ast
import statistics
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_MID = [1, 10, 5.5, 2.0, 2.0]
CHAR_MID = [2, 57, 29.5, 12.25, 11.125]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def midrange(vals):
    x = sorted(Counter(vals).values())
    q = statistics.quantiles(x, n=4, method="inclusive")
    return [
        x[0],
        x[-1],
        round((x[0] + x[-1]) / 2, 12),
        round((q[0] + q[2]) / 2, 12),
        round((q[0] + 2 * statistics.median(x) + q[2]) / 4, 12),
    ]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if midrange(vals) != IDENT_MID:
        errs.append("identifier midrange profile drifted; update pin deliberately")
    if midrange(list("".join(vals))) != CHAR_MID:
        errs.append("identifier character midrange profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzmid = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
