"""control.py identifier gini vs CONTROL.md anchors parity (#4486)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_GINI = 0.506341181077
CHAR_GINI = 0.660942424345


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def gini(vals):
    x = sorted(Counter(vals).values())
    n = len(x)
    s = sum(x)
    return round((2 * sum((i + 1) * v for i, v in enumerate(x))) / (n * s) - (n + 1) / n, 12)


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if gini(vals) != IDENT_GINI:
        errs.append("identifier gini drifted; update pin deliberately")
    if gini(list("".join(vals))) != CHAR_GINI:
        errs.append("identifier character gini drifted; update pin")
    if "control" not in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/control.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzgini = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
