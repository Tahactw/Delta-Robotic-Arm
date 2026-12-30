"""docs_path_check.py identifier harmonic vs DOCS_AUDIT.md anchors parity (#4847)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_HARM = [1.727125862829, 2.079983365888, 2.619047619048, 3.309438162646]
CHAR_HARM = [4.96327023197, 8.615263585237, 15.457142857143, 22.154651236898]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def harmonic(vals):
    x = list(Counter(vals).values())
    n = len(x)
    return [
        round(n / sum(1 / v for v in x), 12),
        round(math.exp(sum(math.log(v) for v in x) / n), 12),
        round(sum(x) / n, 12),
        round(math.sqrt(sum(v * v for v in x) / n), 12),
    ]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if harmonic(vals) != IDENT_HARM:
        errs.append("identifier harmonic profile drifted; update pin deliberately")
    if harmonic(list("".join(vals))) != CHAR_HARM:
        errs.append("identifier character harmonic profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzharm = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
