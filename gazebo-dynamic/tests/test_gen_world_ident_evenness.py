"""gen_world.py identifier evenness vs README.md anchors parity (#5058)."""
import ast
import math
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_EVEN = [0.905421472903, 0.399124881741, 0.615933074854]
CHAR_EVEN = [0.846727941946, 0.44241234834, 0.55247508254]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def evenness(vals):
    c = Counter(vals)
    n = len(vals)
    v = len(c)
    p = [x / n for x in c.values()]
    h = -sum(q * math.log2(q) for q in p)
    d = sum(q * q for q in p)
    return [
        round(h / math.log2(v), 12),
        round((1 / d) / v, 12),
        round(math.exp(h * math.log(2)) / v, 12),
    ]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if evenness(vals) != IDENT_EVEN:
        errs.append("identifier evenness profile drifted; update pin deliberately")
    if evenness(list("".join(vals))) != CHAR_EVEN:
        errs.append("identifier character evenness profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzeven = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
