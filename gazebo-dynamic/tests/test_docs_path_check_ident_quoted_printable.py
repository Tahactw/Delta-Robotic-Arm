"""docs_path_check.py identifier quoted_printable vs DOCS_AUDIT.md anchors parity (#8237)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_QUOTED_PRINTABLE = [6.327272727273, 87, 83]
CHAR_QUOTED_PRINTABLE = [6.181146025878, 418, 406]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def quoted_printable(vals):
    n = len(vals)
    litbits = math.ceil(math.log2(len(set(vals))))
    payload = math.ceil(n * litbits / 8)
    lines = math.ceil(payload / 76)
    total = payload + lines * 2
    return [round(total * 8 / n, 12), total, payload]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if quoted_printable(vals) != IDENT_QUOTED_PRINTABLE:
        errs.append("identifier quoted_printable profile drifted; update pin deliberately")
    if quoted_printable(list("".join(vals))) != CHAR_QUOTED_PRINTABLE:
        errs.append("identifier character quoted_printable profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzquotedprintablezz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
