"""docs_path_check.py identifier simpson vs DOCS_AUDIT.md anchors parity (#5537)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_SIMP = [0.038016528926, 0.961983471074, 26.304347826087, 0.029190992494]
CHAR_SIMP = [0.058695303077, 0.941304696923, 17.03713836661, 0.056952146231]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def simpson(vals):
    n = len(vals)
    freq = list(Counter(vals).values())
    d = sum((f / n) ** 2 for f in freq)
    du = sum(f * (f - 1) for f in freq) / (n * (n - 1))
    return [round(d, 12), round(1 - d, 12), round(1 / d, 12), round(du, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if simpson(vals) != IDENT_SIMP:
        errs.append("identifier simpson profile drifted; update pin deliberately")
    if simpson(list("".join(vals))) != CHAR_SIMP:
        errs.append("identifier character simpson profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzsimp = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
