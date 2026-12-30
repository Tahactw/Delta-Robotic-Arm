"""control.py identifier dominance vs CONTROL.md anchors parity (#4996)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_DOM = [0.159916926272, 0.208722741433, 0.247144340602, 0.318795430945, 0.426791277259]
CHAR_DOM = [0.121979734996, 0.294816835542, 0.437840997662, 0.696414653157, 0.934528448948]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def dominance(vals):
    x = sorted(Counter(vals).values(), reverse=True)
    s = sum(x)
    return [round(sum(x[:k]) / s, 12) for k in (1, 3, 5, 10, 20)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if dominance(vals) != IDENT_DOM:
        errs.append("identifier dominance profile drifted; update pin deliberately")
    if dominance(list("".join(vals))) != CHAR_DOM:
        errs.append("identifier character dominance profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzdom = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
