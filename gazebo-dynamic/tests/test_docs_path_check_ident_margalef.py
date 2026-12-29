"""docs_path_check.py identifier margalef vs DOCS_AUDIT.md anchors parity (#5477)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_MARG = [8.722512766647, 8.935256980468, 20.084327869933]
CHAR_MARG = [5.402468593548, 5.561364728653, 12.439643648873]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def margalef(vals):
    n = len(vals)
    v = len(set(vals))
    return [round((v - 1) / math.log(n), 12), round(v / math.log(n), 12), round((v - 1) / math.log10(n), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if margalef(vals) != IDENT_MARG:
        errs.append("identifier margalef profile drifted; update pin deliberately")
    if margalef(list("".join(vals))) != CHAR_MARG:
        errs.append("identifier character margalef profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzmarg = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
