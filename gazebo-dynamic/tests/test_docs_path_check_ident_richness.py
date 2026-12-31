"""docs_path_check.py identifier richness vs DOCS_AUDIT.md anchors parity (#5027)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_RICH = [0.381818181818, 4.004542874831, 0.795167584463, 8.722512766647]
CHAR_RICH = [0.064695009242, 1.504767531373, 0.564931065921, 5.402468593548]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def richness(vals):
    n = len(vals)
    v = len(set(vals))
    return [
        round(v / n, 12),
        round(v / math.sqrt(n), 12),
        round(math.log(v) / math.log(n), 12),
        round((v - 1) / math.log(n), 12),
    ]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if richness(vals) != IDENT_RICH:
        errs.append("identifier richness profile drifted; update pin deliberately")
    if richness(list("".join(vals))) != CHAR_RICH:
        errs.append("identifier character richness profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzrich = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
