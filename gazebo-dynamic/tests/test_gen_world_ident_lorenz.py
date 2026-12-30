"""gen_world.py identifier lorenz vs README.md anchors parity (#4581)."""
import ast
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_LORENZ = [0.06, 0.162222222222, 0.372222222222, 0.598888888889]
CHAR_LORENZ = [0.016985905313, 0.070473436935, 0.315142753885, 0.65124683773]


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
        self.assertTrue(errors(self.s + "\nzzlorenz = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
