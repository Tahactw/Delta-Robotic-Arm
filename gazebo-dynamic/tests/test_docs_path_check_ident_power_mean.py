"""docs_path_check.py identifier power-mean vs DOCS_AUDIT.md anchors parity (#4877)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_PM = [1.512032541451, 1.727125862829, 2.079983365888, 2.619047619048, 3.309438162646, 4.030520500724]
CHAR_PM = [3.653426585678, 4.96327023197, 8.615263585237, 15.457142857143, 22.154651236898, 27.227177174206]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def power_means(vals):
    x = list(Counter(vals).values())
    n = len(x)
    out = []
    for p in (-2, -1, 0, 1, 2, 3):
        if p == 0:
            out.append(round(math.exp(sum(math.log(v) for v in x) / n), 12))
        else:
            out.append(round((sum(v ** p for v in x) / n) ** (1 / p), 12))
    return out


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if power_means(vals) != IDENT_PM:
        errs.append("identifier power-mean profile drifted; update pin deliberately")
    if power_means(list("".join(vals))) != CHAR_PM:
        errs.append("identifier character power-mean profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzpm = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
