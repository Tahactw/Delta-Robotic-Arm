"""gen_world.py identifier turnover vs README.md anchors parity (#5178)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_TURN = [149, 106, 87, 168, 0.517857142857]
CHAR_TURN = [47, 45, 44, 48, 0.916666666667]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def turnover(vals):
    h = len(vals) // 2
    a = set(vals[:h])
    b = set(vals[h:])
    return [len(a), len(b), len(a & b), len(a | b), round(len(a & b) / len(a | b), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if turnover(vals) != IDENT_TURN:
        errs.append("identifier turnover profile drifted; update pin deliberately")
    if turnover(list("".join(vals))) != CHAR_TURN:
        errs.append("identifier character turnover profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzturn = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
