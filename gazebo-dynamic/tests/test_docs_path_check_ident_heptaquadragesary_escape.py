"""docs_path_check.py identifier heptaquadragesary_escape vs DOCS_AUDIT.md anchors parity (#9948)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_HEPTAQUADRAGESARY_ESCAPE = [8.727272727273, 120, 83]
CHAR_HEPTAQUADRAGESARY_ESCAPE = [8.650646950092, 585, 406]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def heptaquadragesary_escape(vals):
    n = len(vals)
    litbits = math.ceil(math.log2(len(set(vals))))
    payload = math.ceil(n * litbits / 8)
    total = math.ceil(payload * 8 / math.log2(47))
    return [round(total * 8 / n, 12), total, payload]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if heptaquadragesary_escape(vals) != IDENT_HEPTAQUADRAGESARY_ESCAPE:
        errs.append("identifier heptaquadragesary_escape profile drifted; update pin deliberately")
    if heptaquadragesary_escape(list("".join(vals))) != CHAR_HEPTAQUADRAGESARY_ESCAPE:
        errs.append("identifier character heptaquadragesary_escape profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzheptaquadragesaryescapezz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
