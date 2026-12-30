"""gen_world.py identifier good-toulmin vs README.md anchors parity (#5898)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_GT = [30, 46, 12, 20, 11, 172.09375, 155, 172]
CHAR_GT = [1, 2, 1, 5, 1, 47.84375, 44, 2]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def good_toulmin(vals):
    freq = list(Counter(vals).values())
    v = len(freq)
    f = {i: sum(1 for x in freq if x == i) for i in range(1, 6)}
    extrap = [
        round(v + sum(((-1) ** (i + 1)) * (m ** i) * f[i] for i in range(1, 6)), 12)
        for m in (0.5, 1, 2)
    ]
    return [f[1], f[2], f[3], f[4], f[5]] + extrap


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if good_toulmin(vals) != IDENT_GT:
        errs.append("identifier good-toulmin profile drifted; update pin deliberately")
    if good_toulmin(list("".join(vals))) != CHAR_GT:
        errs.append("identifier character good-toulmin profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzgt = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
