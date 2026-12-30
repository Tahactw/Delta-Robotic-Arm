"""control.py identifier lorenz vs CONTROL.md anchors parity (#4579)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 963
DISTINCT_COUNT = 183
IDENT_LORENZ = [0.06230529595, 0.178608515057, 0.384215991693, 0.582554517134]
CHAR_LORENZ = [0.005261106781, 0.039555728761, 0.228760717069, 0.562159002338]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def lorenz(vals):
    freq = sorted(Counter(vals).values())
    n = len(freq)
    s = sum(freq)
    return [round(sum(freq[:max(1, int(n * q))]) / s, 12) for q in (0.25, 0.5, 0.75, 0.9)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if lorenz(vals) != IDENT_LORENZ:
        errs.append("identifier lorenz shares drifted; update pin deliberately")
    if lorenz(list("".join(vals))) != CHAR_LORENZ:
        errs.append("identifier character lorenz shares drifted; update pin")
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
        self.assertTrue(errors(self.s + "\nzzlorenz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
