"""gen_world.py identifier octaicosary_escape vs README.md anchors parity (#9379)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_OCTAICOSARY_ESCAPE = [13.315555555556, 1498, 900]
CHAR_OCTAICOSARY_ESCAPE = [9.989157932779, 3455, 2076]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def octaicosary_escape(vals):
    n = len(vals)
    litbits = math.ceil(math.log2(len(set(vals))))
    payload = math.ceil(n * litbits / 8)
    total = math.ceil(payload * 8 / math.log2(28))
    return [round(total * 8 / n, 12), total, payload]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if octaicosary_escape(vals) != IDENT_OCTAICOSARY_ESCAPE:
        errs.append("identifier octaicosary_escape profile drifted; update pin deliberately")
    if octaicosary_escape(list("".join(vals))) != CHAR_OCTAICOSARY_ESCAPE:
        errs.append("identifier character octaicosary_escape profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzoctaicosaryescapezz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
