"""gen_world.py identifier margalef vs README.md anchors parity (#5478)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_MARG = [24.5501776669, 24.697184718797, 56.528873126159]
CHAR_MARG = [5.930211020864, 6.056385723436, 13.654815494951]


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
        self.assertTrue(errors(self.s + "\nzzmarg = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
