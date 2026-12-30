"""control.py identifier lmoment vs CONTROL.md anchors parity (#4906)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_LM = [5.262295081967, 2.679156908665, 0.562029316837, 0.443634426566]
CHAR_LM = [111.565217391304, 75.376811594203, 0.481956888633, 0.193619080851]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lmoments(vals):
    x = sorted(Counter(vals).values())
    n = len(x)
    b = [
        sum(x[i] * (i / (n - 1)) ** r for i in range(n)) / n if r else sum(x) / n
        for r in range(4)
    ]
    l1 = b[0]
    l2 = 2 * b[1] - b[0]
    l3 = 6 * b[2] - 6 * b[1] + b[0]
    l4 = 20 * b[3] - 30 * b[2] + 12 * b[1] - b[0]
    return [round(l1, 12), round(l2, 12), round(l3 / l2, 12), round(l4 / l2, 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lmoments(vals) != IDENT_LM:
        errs.append("identifier lmoment profile drifted; update pin deliberately")
    if lmoments(list("".join(vals))) != CHAR_LM:
        errs.append("identifier character lmoment profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlm = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
