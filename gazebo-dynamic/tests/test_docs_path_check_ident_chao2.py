"""docs_path_check.py identifier chao2 vs DOCS_AUDIT.md anchors parity (#5777)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_CHAO2 = [14, 14, 49.0, 48.011515151515]
CHAR_CHAO2 = [0, 8, 35.0, 35.0]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def chao2(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    t = len(vals)
    q1 = sum(1 for f in freq if f == 1)
    q2 = sum(1 for f in freq if f == 2)
    classic = v + q1 * q1 / (2 * q2) if q2 else v + q1 * (q1 - 1) / 2
    bc = v + ((t - 1) / t) * q1 * (q1 - 1) / (2 * (q2 + 1))
    return [q1, q2, round(classic, 12), round(bc, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if chao2(vals) != IDENT_CHAO2:
        errs.append("identifier chao2 profile drifted; update pin deliberately")
    if chao2(list("".join(vals))) != CHAR_CHAO2:
        errs.append("identifier character chao2 profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzchao2 = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
