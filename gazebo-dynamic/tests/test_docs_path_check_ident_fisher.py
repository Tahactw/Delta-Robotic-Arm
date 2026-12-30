"""docs_path_check.py identifier fisher vs DOCS_AUDIT.md anchors parity (#5447)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_FISHER = [24.816968319893, 0.815921032574, 20.248686416912]
CHAR_FISHER = [8.363415072648, 0.984776170303, 8.2360918659]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def fisher(vals):
    n = len(vals)
    v = len(set(vals))
    lo, hi = 1e-9, 1e6
    for _ in range(200):
        a = (lo + hi) / 2
        if a * math.log(1 + n / a) > v:
            hi = a
        else:
            lo = a
    a = (lo + hi) / 2
    x = n / (n + a)
    return [round(a, 12), round(x, 12), round(a * x, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if fisher(vals) != IDENT_FISHER:
        errs.append("identifier fisher profile drifted; update pin deliberately")
    if fisher(list("".join(vals))) != CHAR_FISHER:
        errs.append("identifier character fisher profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzfisher = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
