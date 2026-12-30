"""gen_world.py identifier entropy vs README.md anchors parity (#4458)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_ENTROPY = 6.693162929101
CHAR_ENTROPY = 4.728943804081


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def entropy(vals):
    counts = Counter(vals)
    n = len(vals)
    return round(-sum((v / n) * math.log2(v / n) for v in counts.values()), 12)


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if entropy(vals) != IDENT_ENTROPY:
        errs.append("identifier entropy drifted; update pin deliberately")
    if entropy(list("".join(vals))) != CHAR_ENTROPY:
        errs.append("identifier character entropy drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzentropy = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
