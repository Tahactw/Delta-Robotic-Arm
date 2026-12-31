"""control.py identifier pentatriacontary_escape vs CONTROL.md anchors parity (#9587)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_PENTATRIACONTARY_ESCAPE = [12.477673935618, 1502, 963]
CHAR_PENTATRIACONTARY_ESCAPE = [9.35931410756, 6004, 3849]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def pentatriacontary_escape(vals):
    n = len(vals)
    litbits = math.ceil(math.log2(len(set(vals))))
    payload = math.ceil(n * litbits / 8)
    total = math.ceil(payload * 8 / math.log2(35))
    return [round(total * 8 / n, 12), total, payload]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if pentatriacontary_escape(vals) != IDENT_PENTATRIACONTARY_ESCAPE:
        errs.append("identifier pentatriacontary_escape profile drifted; update pin deliberately")
    if pentatriacontary_escape(list("".join(vals))) != CHAR_PENTATRIACONTARY_ESCAPE:
        errs.append("identifier character pentatriacontary_escape profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzpentatriacontaryescapezz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
