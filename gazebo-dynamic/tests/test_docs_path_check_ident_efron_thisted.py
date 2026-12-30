"""docs_path_check.py identifier efron-thisted vs DOCS_AUDIT.md anchors parity (#5807)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_ET = [14, 14, 7.0, 49.0, 0.127272727273]
CHAR_ET = [0, 8, 0.0, 35.0, 0.0]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def efron_thisted(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    n = len(vals)
    f1 = sum(1 for f in freq if f == 1)
    f2 = sum(1 for f in freq if f == 2)
    unseen = f1 * f1 / (2 * f2) if f2 else f1 * (f1 - 1) / 2
    return [f1, f2, round(unseen, 12), round(v + unseen, 12), round(f1 / n, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if efron_thisted(vals) != IDENT_ET:
        errs.append("identifier efron-thisted profile drifted; update pin deliberately")
    if efron_thisted(list("".join(vals))) != CHAR_ET:
        errs.append("identifier character efron-thisted profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzet = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
