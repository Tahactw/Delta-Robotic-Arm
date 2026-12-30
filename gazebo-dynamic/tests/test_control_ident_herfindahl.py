"""control.py identifier herfindahl vs CONTROL.md anchors parity (#4546)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_HHI = 0.032480059178
CHAR_HHI = 0.061047276302


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def hhi(vals):
    counts = Counter(vals)
    n = len(vals)
    return round(sum((v / n) ** 2 for v in counts.values()), 12)


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if hhi(vals) != IDENT_HHI:
        errs.append("identifier herfindahl drifted; update pin deliberately")
    if hhi(list("".join(vals))) != CHAR_HHI:
        errs.append("identifier character herfindahl drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzherf = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
