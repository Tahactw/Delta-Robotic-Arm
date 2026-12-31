"""control.py identifier tritriacontary_escape vs CONTROL.md anchors parity (#9527)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_TRITRIACONTARY_ESCAPE = [12.693665628245, 1528, 963]
CHAR_TRITRIACONTARY_ESCAPE = [9.516757599376, 6105, 3849]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def tritriacontary_escape(vals):
    n = len(vals)
    litbits = math.ceil(math.log2(len(set(vals))))
    payload = math.ceil(n * litbits / 8)
    total = math.ceil(payload * 8 / math.log2(33))
    return [round(total * 8 / n, 12), total, payload]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if tritriacontary_escape(vals) != IDENT_TRITRIACONTARY_ESCAPE:
        errs.append("identifier tritriacontary_escape profile drifted; update pin deliberately")
    if tritriacontary_escape(list("".join(vals))) != CHAR_TRITRIACONTARY_ESCAPE:
        errs.append("identifier character tritriacontary_escape profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzztritriacontaryescapezz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
