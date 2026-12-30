"""docs_path_check.py identifier dominance vs DOCS_AUDIT.md anchors parity (#4997)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_DOM = [0.090909090909, 0.227272727273, 0.327272727273, 0.509090909091, 0.727272727273]
CHAR_DOM = [0.105360443623, 0.28280961183, 0.441774491682, 0.683918669131, 0.918669131238]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def dominance(vals):
    x = sorted(Counter(vals).values(), reverse=True)
    s = sum(x)
    return [round(sum(x[:k]) / s, 12) for k in (1, 3, 5, 10, 20)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if dominance(vals) != IDENT_DOM:
        errs.append("identifier dominance profile drifted; update pin deliberately")
    if dominance(list("".join(vals))) != CHAR_DOM:
        errs.append("identifier character dominance profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzdom = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
