"""docs_path_check.py identifier atkinson vs DOCS_AUDIT.md anchors parity (#4607)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_ATKINSON = [0.112056080725, 0.205824533025]
CHAR_ATKINSON = [0.236088994878, 0.44263544273]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def atkinson(vals, eps):
    x = list(Counter(vals).values())
    n = len(x)
    mu = sum(x) / n
    if eps == 1:
        ede = math.exp(sum(math.log(v) for v in x) / n)
    else:
        ede = (sum(v ** (1 - eps) for v in x) / n) ** (1 / (1 - eps))
    return round(1 - ede / mu, 12)


def indices(vals):
    return [atkinson(vals, eps) for eps in (0.5, 1.0)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if indices(vals) != IDENT_ATKINSON:
        errs.append("identifier atkinson indices drifted; update pin deliberately")
    if indices(list("".join(vals))) != CHAR_ATKINSON:
        errs.append("identifier character atkinson indices drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzatk = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
