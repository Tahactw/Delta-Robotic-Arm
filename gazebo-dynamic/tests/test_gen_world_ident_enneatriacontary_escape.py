"""gen_world.py identifier enneatriacontary_escape vs README.md anchors parity (#9709)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_ENNEATRIACONTARY_ESCAPE = [12.115555555556, 1363, 900]
CHAR_ENNEATRIACONTARY_ESCAPE = [9.087097940007, 3143, 2076]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def enneatriacontary_escape(vals):
    n = len(vals)
    litbits = math.ceil(math.log2(len(set(vals))))
    payload = math.ceil(n * litbits / 8)
    total = math.ceil(payload * 8 / math.log2(39))
    return [round(total * 8 / n, 12), total, payload]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if enneatriacontary_escape(vals) != IDENT_ENNEATRIACONTARY_ESCAPE:
        errs.append("identifier enneatriacontary_escape profile drifted; update pin deliberately")
    if enneatriacontary_escape(list("".join(vals))) != CHAR_ENNEATRIACONTARY_ESCAPE:
        errs.append("identifier character enneatriacontary_escape profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzenneatriacontaryescapezz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
