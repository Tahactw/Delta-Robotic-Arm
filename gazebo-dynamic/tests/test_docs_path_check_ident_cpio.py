"""docs_path_check.py identifier cpio vs DOCS_AUDIT.md anchors parity (#7487)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 110
DISTINCT_COUNT = 42
IDENT_CPIO = [22.4, 308, 83]
CHAR_CPIO = [9.345656192237, 632, 406]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def cpio(vals):
    n = len(vals)
    litbits = math.ceil(math.log2(len(set(vals))))
    payload = math.ceil(n * litbits / 8)

    def pad(x):
        return (4 - x % 4) % 4

    total = 110 + pad(110) + payload + pad(payload) + 110 + pad(110)
    return [round(total * 8 / n, 12), total, payload]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if cpio(vals) != IDENT_CPIO:
        errs.append("identifier cpio profile drifted; update pin deliberately")
    if cpio(list("".join(vals))) != CHAR_CPIO:
        errs.append("identifier character cpio profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzcpio = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
