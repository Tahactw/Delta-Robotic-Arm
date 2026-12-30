"""control.py identifier yule vs CONTROL.md anchors parity (#5356)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_YULE = [314.416375790004, 0.003180495919, 30121]
CHAR_YULE = [608.524204948821, 0.001643320006, 1607828]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def yule(vals):
    n = len(vals)
    s2 = sum(f * f for f in Counter(vals).values())
    k = 10000 * (s2 - n) / (n * n)
    return [round(k, 12), round(1 / k, 12), s2]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if yule(vals) != IDENT_YULE:
        errs.append("identifier yule profile drifted; update pin deliberately")
    if yule(list("".join(vals))) != CHAR_YULE:
        errs.append("identifier character yule profile drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzyule = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
