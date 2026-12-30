"""gen_world.py identifier gini vs README.md anchors parity (#4488)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_GINI = 0.512645502646
CHAR_GINI = 0.585208107457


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
    if "gen_world" in doc:
        errs.append("README.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/gen_world.py").read_text()
        self.d = (GD / "README.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzgini = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
