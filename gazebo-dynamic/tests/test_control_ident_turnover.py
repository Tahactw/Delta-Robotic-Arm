"""control.py identifier turnover vs CONTROL.md anchors parity (#5176)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_TURN = [167, 132, 116, 183, 0.633879781421]
CHAR_TURN = [46, 32, 32, 46, 0.695652173913]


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
        self.assertTrue(errors(self.s + "\nzzturn = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
