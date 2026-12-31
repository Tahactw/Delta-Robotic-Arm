"""control.py identifier pentaquadragesary_escape vs CONTROL.md anchors parity (#9887)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_PENTAQUADRAGESARY_ESCAPE = [11.655244029076, 1403, 963]
CHAR_PENTAQUADRAGESARY_ESCAPE = [8.740452065472, 5607, 3849]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def pentaquadragesary_escape(vals):
    n = len(vals)
    litbits = math.ceil(math.log2(len(set(vals))))
    payload = math.ceil(n * litbits / 8)
    total = math.ceil(payload * 8 / math.log2(45))
    return [round(total * 8 / n, 12), total, payload]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if pentaquadragesary_escape(vals) != IDENT_PENTAQUADRAGESARY_ESCAPE:
        errs.append("identifier pentaquadragesary_escape profile drifted; update pin deliberately")
    if pentaquadragesary_escape(list("".join(vals))) != CHAR_PENTAQUADRAGESARY_ESCAPE:
        errs.append("identifier character pentaquadragesary_escape profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzpentaquadragesaryescapezz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
