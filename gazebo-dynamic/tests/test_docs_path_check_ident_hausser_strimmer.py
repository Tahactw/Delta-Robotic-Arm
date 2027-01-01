"""docs_path_check.py identifier hausser-strimmer vs DOCS_AUDIT.md anchors parity (#6047)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_HS = [0.621210195939, 3.496863489189, 3.700042746095]
CHAR_HS = [0.057866289604, 3.080710102754, 3.138750258888]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def hausser_strimmer(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    p = [f / n for f in freq]
    t = 1 / v
    lam = (1 - sum(x * x for x in p)) / ((n - 1) * sum((t - x) ** 2 for x in p)) if v > 1 else 1
    lam = min(1, max(0, lam))
    q = [lam * t + (1 - lam) * x for x in p]
    plugin = sum(-x * math.log(x) for x in p)
    est = sum(-x * math.log(x) for x in q)
    return [round(lam, 12), round(plugin, 12), round(est, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if hausser_strimmer(vals) != IDENT_HS:
        errs.append("identifier hausser-strimmer profile drifted; update pin deliberately")
    if hausser_strimmer(list("".join(vals))) != CHAR_HS:
        errs.append("identifier character hausser-strimmer profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzhs = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
