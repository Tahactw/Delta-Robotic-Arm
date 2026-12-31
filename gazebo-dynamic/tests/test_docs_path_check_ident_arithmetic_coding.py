"""docs_path_check.py identifier arithmetic-coding vs DOCS_AUDIT.md anchors parity (#6437)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_ARITH = [5.044907614518, 5.611096349817, 0.566188735299]
CHAR_ARITH = [4.44452518766, 4.615865394777, 0.171340207117]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def arithmetic_coding(vals):
    freq = Counter(vals)
    n = len(vals)
    v = len(freq)
    ideal = sum(-f * math.log2(f / n) for f in freq.values())
    counts = Counter()
    adapt = 0
    for i, x in enumerate(vals):
        p = (counts[x] + 0.5) / (i + 0.5 * v)
        adapt += -math.log2(p)
        counts[x] += 1
    return [round(ideal / n, 12), round(adapt / n, 12), round((adapt - ideal) / n, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if arithmetic_coding(vals) != IDENT_ARITH:
        errs.append("identifier arithmetic-coding profile drifted; update pin deliberately")
    if arithmetic_coding(list("".join(vals))) != CHAR_ARITH:
        errs.append("identifier character arithmetic-coding profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzarith = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
