"""gen_world.py identifier tar vs README.md anchors parity (#7455)."""
import ast
import math
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_TAR = [22.755555555556, 5, 900]
CHAR_TAR = [11.842428623057, 8, 2076]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def tar(vals):
    n = len(vals)
    litbits = math.ceil(math.log2(len(set(vals))))
    payload_bytes = math.ceil(n * litbits / 8)
    blocks = 1 + math.ceil(payload_bytes / 512) + 2
    return [round(blocks * 512 * 8 / n, 12), blocks, payload_bytes]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if tar(vals) != IDENT_TAR:
        errs.append("identifier tar profile drifted; update pin deliberately")
    if tar(list("".join(vals))) != CHAR_TAR:
        errs.append("identifier character tar profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzztaar = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
